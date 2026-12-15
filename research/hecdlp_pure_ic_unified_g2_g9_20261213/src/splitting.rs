//! Unified Multi-Genus (`g = 2..=9`) Pure Index-Calculus Divisor Splitting Primitives:
//! canonical degree-1 factor base `FactorBase1`, irreducible quadratic large-prime places
//! `QuadPlace`, pure algebraic Cantor-Zassenhaus linear & quadratic root extraction, and
//! batch smoothness classification (`BatchClass`). Strictly Pure Index Calculus (0 walks).

use crate::bigint::Prng;
use crate::curve::{CurveG, DivG};
use crate::field::{Fp, Poly};

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Deg1Place {
    pub x: u64,
    pub y_canon: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct QuadPlace {
    pub q0: u64,
    pub q1: u64,
    pub v0_canon: u64,
    pub v1_canon: u64,
}

#[derive(Clone, Debug)]
pub struct FactorBase1 {
    pub p: u64,
    pub places: Vec<Deg1Place>,
    pub by_x: Vec<Option<usize>>,
    pub all_places: Vec<Deg1Place>,
    pub all_by_x: Vec<Option<usize>>,
    pub is_weierstrass_x: Vec<bool>,
}

impl FactorBase1 {
    pub fn build_capped(curve: &CurveG, max_fb: Option<usize>) -> Self {
        let p = curve.p();
        let mut all_places = Vec::new();
        let mut all_by_x = vec![None; p as usize];
        let mut is_weierstrass_x = vec![false; p as usize];
        for x in 0..p {
            let rhs = curve.k.poly_eval(&curve.f, x);
            if rhs == 0 {
                is_weierstrass_x[x as usize] = true;
                continue;
            }
            if let Some(s) = curve.k.sqrt(rhs) {
                let y_canon = s.min(p - s);
                let idx = all_places.len();
                all_places.push(Deg1Place { x, y_canon });
                all_by_x[x as usize] = Some(idx);
            }
        }
        let fb_len = match max_fb {
            Some(cap) => all_places.len().min(cap),
            None => all_places.len(),
        };
        let places = all_places[..fb_len].to_vec();
        let mut by_x = vec![None; p as usize];
        for (i, pl) in places.iter().enumerate() {
            by_x[pl.x as usize] = Some(i);
        }
        Self {
            p,
            places,
            by_x,
            all_places,
            all_by_x,
            is_weierstrass_x,
        }
    }

    pub fn build(curve: &CurveG) -> Self {
        Self::build_capped(curve, None)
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

    #[inline]
    pub fn resolve_any_deg1(&self, x: u64, y: u64) -> Result<Option<(usize, i8)>, &'static str> {
        if y == 0 {
            if self.is_weierstrass_x[x as usize] {
                return Ok(None);
            }
            return Err("point with y=0 is not a Weierstrass root");
        }
        let idx = self.all_by_x[x as usize].ok_or("x-coordinate not on curve")?;
        let y_c = self.all_places[idx].y_canon;
        if y == y_c {
            Ok(Some((idx, 1)))
        } else if y + y_c == self.p {
            Ok(Some((idx, -1)))
        } else {
            Err("y-coordinate mismatch on curve point")
        }
    }
}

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

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BatchClass {
    Smooth0Lp,
    Deg1OneLp,
    Deg1TwoLp,
    QuadOneLp,
    QuadTwoLp,
    Rejected,
}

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

    pub fn canonicalize(&mut self) {
        self.deg1_terms.retain(|&(_, c)| c != 0);
        self.deg1_terms.sort_unstable_by_key(|&(i, _)| i);
        let mut merged1: Vec<(usize, i32)> = Vec::with_capacity(self.deg1_terms.len());
        for (idx, c) in self.deg1_terms.drain(..) {
            if let Some(last) = merged1.last_mut() {
                if last.0 == idx {
                    last.1 += c;
                    continue;
                }
            }
            merged1.push((idx, c));
        }
        merged1.retain(|&(_, c)| c != 0);
        self.deg1_terms = merged1;

        self.quad_terms.retain(|&(_, c)| c != 0);
        self.quad_terms.sort_unstable_by_key(|&(q, _)| q);
        let mut merged2: Vec<(QuadPlace, i32)> = Vec::with_capacity(self.quad_terms.len());
        for (qp, c) in self.quad_terms.drain(..) {
            if let Some(last) = merged2.last_mut() {
                if last.0 == qp {
                    last.1 += c;
                    continue;
                }
            }
            merged2.push((qp, c));
        }
        merged2.retain(|&(_, c)| c != 0);
        self.quad_terms = merged2;
    }

    pub fn reconstruct_divisor(&self, curve: &CurveG, fb: &FactorBase1) -> DivG {
        let mut acc = DivG::IDENTITY;
        for &(idx, coeff) in &self.deg1_terms {
            if coeff == 0 {
                continue;
            }
            let pl = fb.all_places[idx];
            let pt = curve
                .point(pl.x, pl.y_canon)
                .expect("FB place lies on curve");
            let term = if coeff > 0 {
                curve.mul_u64(pt, coeff as u64)
            } else {
                curve.neg(curve.mul_u64(pt, (-coeff) as u64))
            };
            acc = curve.add(acc, term);
        }
        for &(qp, coeff) in &self.quad_terms {
            if coeff == 0 {
                continue;
            }
            let qd = curve
                .quad_divisor(qp.q0, qp.q1, qp.v0_canon, qp.v1_canon)
                .expect("QuadPlace lies on curve");
            let term = if coeff > 0 {
                curve.mul_u64(qd, coeff as u64)
            } else {
                curve.neg(curve.mul_u64(qd, (-coeff) as u64))
            };
            acc = curve.add(acc, term);
        }
        acc
    }
}

pub fn extract_linear_roots(k: &Fp, g: &Poly, rng: &mut Prng, out: &mut Vec<u64>) {
    let g = k.poly_make_monic(g);
    let d = g.deg();
    if d == 0 {
        return;
    }
    if d == 1 {
        out.push(k.neg(g.coeff(0)));
        return;
    }
    if d == 2 {
        let b = g.coeff(1);
        let c = g.coeff(0);
        let disc = k.sub(k.sqr(b), k.mul(4 % k.p, c));
        if let Some(s) = k.sqrt(disc) {
            let inv2 = (k.p + 1) >> 1;
            let nb = k.neg(b);
            let r1 = k.mul(k.add(nb, s), inv2);
            let r2 = k.mul(k.sub(nb, s), inv2);
            out.push(r1);
            if r2 != r1 {
                out.push(r2);
            }
        }
        return;
    }
    let exp = (k.p - 1) >> 1;
    let one = Poly::ONE;
    loop {
        let a = rng.next_u64() % k.p;
        let lin = Poly::from_slice(&[a, 1]);
        let pw = k.poly_pow_mod(lin, exp, &g);
        let diff = k.poly_sub(&pw, &one);
        let split = k.poly_gcd(&diff, &g);
        if split.deg() > 0 && split.deg() < d {
            let (quo, _) = k.poly_div_rem(&g, &split);
            extract_linear_roots(k, &split, rng, out);
            extract_linear_roots(k, &quo, rng, out);
            return;
        }
    }
}

pub fn extract_irreducible_quads(k: &Fp, g: &Poly, rng: &mut Prng, out: &mut Vec<Poly>) {
    let g = k.poly_make_monic(g);
    let d = g.deg();
    if d == 0 {
        return;
    }
    if d == 2 {
        out.push(g);
        return;
    }
    debug_assert!(d.is_multiple_of(2));
    let exp_p2 = (u128::from(k.p) * u128::from(k.p) - 1) >> 1;
    let one = Poly::ONE;
    loop {
        let mut r_poly = Poly::ZERO;
        r_poly.n = d.min(4);
        for i in 0..r_poly.n {
            r_poly.c[i] = rng.next_u64() % k.p;
        }
        r_poly.trim();
        if r_poly.deg() == 0 {
            continue;
        }
        let mut acc = Poly::ONE;
        let mut base = k.poly_rem(&r_poly, &g);
        let mut e = exp_p2;
        while e > 0 {
            if (e & 1) == 1 {
                acc = k.poly_mul_mod(&acc, &base, &g);
            }
            e >>= 1;
            if e > 0 {
                base = k.poly_mul_mod(&base, &base, &g);
            }
        }
        let diff = k.poly_sub(&acc, &one);
        let split = k.poly_gcd(&diff, &g);
        if split.deg() > 0 && split.deg() < d {
            let (quo, _) = k.poly_div_rem(&g, &split);
            extract_irreducible_quads(k, &split, rng, out);
            extract_irreducible_quads(k, &quo, rng, out);
            return;
        }
    }
}

pub fn classify_odd_from_remainders(
    curve: &CurveG,
    fb: &FactorBase1,
    divs: &[(Poly, Poly)],
    us: &[Poly],
    rems: &[Poly],
    allow_quad_2lp: bool,
    rng: &mut Prng,
) -> Vec<(BatchClass, Option<SplitDecomposition>)> {
    let k = &curve.k;
    let x_poly = Poly::from_slice(&[0, 1]);
    let mut out = Vec::with_capacity(divs.len());

    for ((_u_raw, v_raw), (u, rem)) in divs.iter().zip(us.iter().zip(rems.iter())) {
        let du = u.deg();
        if du == 0 {
            out.push((BatchClass::Smooth0Lp, Some(SplitDecomposition::default())));
            continue;
        }
        let g_fb = k.poly_gcd(rem, u);
        let mut cof = *u;
        let mut dec = SplitDecomposition::default();
        let mut deg1_lps = 0usize;

        if g_fb.deg() > 0 {
            let mut cur_g = g_fb;
            while cur_g.deg() > 0 {
                let mut roots = Vec::new();
                extract_linear_roots(k, &cur_g, rng, &mut roots);
                for r in roots {
                    while k.poly_eval(&cof, r) == 0 {
                        let lin = Poly::from_slice(&[k.neg(r), 1]);
                        let (q, _) = k.poly_div_rem(&cof, &lin);
                        cof = q;
                        let yr = k.poly_eval(v_raw, r);
                        if let Ok(Some((ui, sgn))) = fb.resolve_any_deg1(r, yr) {
                            if ui >= fb.len() {
                                deg1_lps += 1;
                            }
                            dec.accumulate_deg1(ui, i32::from(sgn));
                        }
                    }
                }
                cur_g = k.poly_gcd(&g_fb, &cof);
            }
        }

        let dc = cof.deg();
        if dc == 0 {
            dec.canonicalize();
            if deg1_lps == 0 {
                out.push((BatchClass::Smooth0Lp, Some(dec)));
            } else if deg1_lps == 1 {
                out.push((BatchClass::Deg1OneLp, Some(dec)));
            } else if deg1_lps == 2 {
                out.push((BatchClass::Deg1TwoLp, Some(dec)));
            } else {
                out.push((BatchClass::Rejected, None));
            }
            continue;
        }

        if deg1_lps > 0 {
            out.push((BatchClass::Rejected, None));
            continue;
        }

        if dc == 2 {
            let cof_m = k.poly_make_monic(&cof);
            let v_q = k.poly_rem(v_raw, &cof_m);
            match canonicalize_quad_place(
                k,
                cof_m.coeff(0),
                cof_m.coeff(1),
                v_q.coeff(0),
                v_q.coeff(1),
            ) {
                Ok(Some((qp, sgn))) => {
                    dec.accumulate_quad(qp, i32::from(sgn));
                    dec.canonicalize();
                    out.push((BatchClass::QuadOneLp, Some(dec)));
                }
                Ok(None) => {
                    dec.canonicalize();
                    out.push((BatchClass::QuadOneLp, Some(dec)));
                }
                Err(_) => out.push((BatchClass::Rejected, None)),
            }
            continue;
        }

        if dc == 4 && allow_quad_2lp {
            let cof_m = k.poly_make_monic(&cof);
            let h1 = k.poly_pow_mod(x_poly, k.p, &cof_m);
            let h2 = k.poly_compose_mod(&h1, &h1, &cof_m);
            let g2 = k.poly_gcd(&k.poly_sub(&h2, &x_poly), &cof_m);
            if g2.deg() == 4 {
                let mut quads = Vec::new();
                extract_irreducible_quads(k, &cof_m, rng, &mut quads);
                if quads.len() == 2 {
                    let mut ok_q = true;
                    for qm in quads {
                        let v_q = k.poly_rem(v_raw, &qm);
                        match canonicalize_quad_place(
                            k,
                            qm.coeff(0),
                            qm.coeff(1),
                            v_q.coeff(0),
                            v_q.coeff(1),
                        ) {
                            Ok(Some((qp, sgn))) => dec.accumulate_quad(qp, i32::from(sgn)),
                            Ok(None) => {}
                            Err(_) => {
                                ok_q = false;
                                break;
                            }
                        }
                    }
                    if ok_q {
                        dec.canonicalize();
                        out.push((BatchClass::QuadTwoLp, Some(dec)));
                        continue;
                    }
                }
            }
        }

        out.push((BatchClass::Rejected, None));
    }

    out
}
