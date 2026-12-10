//! Increment 3a — `Jac(X)(F_47)` infrastructure: rational point enumeration
//! and rational zero divisors of the degree-4 basis forms on X.
//!
//! The plane quartic X (frozen instance) has 41 rational points (increment 1:
//! #X(F_47) = 41). This module:
//!
//! 1. enumerates `X(F_47)` (affine chart z=1 by x-fibre root counting, plus
//!    the line at infinity);
//! 2. takes the degree-4 basis: monomials `x^i y^j z^l`, `i+j+l = 4`,
//!    `i <= 3` (the quartic's `x^4` coefficient 42 is a unit, so `x^4`
//!    reduces); dimension check `h^0(O(4H)) = 4*4 - 2 = 14`;
//! 3. computes, at each rational point P and for each basis monomial G, the
//!    intersection multiplicity `I_P(X, G)` via the local branch of X at P:
//!    translate P to the origin in a chart where X is smooth (all points of X
//!    are smooth), solve the branch `v = phi(u)` (or `u = psi(v)`) by
//!    undetermined coefficients mod u^K (K = 20 > Bézout bound 16), then
//!    `I_P(X, G) = ord G(u, phi(u))`. No factorisation needed.
//!
//! The rational zero divisor `pi(div(G))` is then `sum_P I_P(X, G) * P`. The
//! lattice experiment (projected differences, index against 90523) is in the
//! tests / next step.

use crate::ff::{Field, PrimeField};
use crate::instance::{x_terms, P};

/// A point of X(F_47) in homogeneous coordinates [x : y : z], first nonzero
/// coordinate 1 (deterministic canonical representative).
#[derive(Clone, Copy, PartialEq, Eq, Debug, Hash, PartialOrd, Ord)]
pub struct XPoint(pub [u64; 3]);

/// The 14 degree-4 basis monomials (i,j,l) with i+j+l = 4, i <= 3.
pub const BASIS4: [((u64, u64, u64)); 14] = [
    (0, 0, 4), (0, 1, 3), (0, 2, 2), (0, 3, 1), (0, 4, 0),
    (1, 0, 3), (1, 1, 2), (1, 2, 1), (1, 3, 0),
    (2, 0, 2), (2, 1, 1), (2, 2, 0),
    (3, 0, 1), (3, 1, 0),
];

pub struct QuarticData {
    pub pf: PrimeField,
    /// F's homogeneous coefficients: coeff[i][j][l] = coefficient of x^i y^j z^l.
    pub coeff: [[[u64; 5]; 5]; 5],
    /// The 41 rational points in deterministic order.
    pub points: Vec<XPoint>,
    idx: std::collections::HashMap<XPoint, usize>,
}

/// Binomial coefficient mod 47 (n, k <= 20 here).
fn binom(pf: &PrimeField, n: u64, k: u64) -> u64 {
    if k > n {
        return 0;
    }
    let mut r = 1u64;
    for i in 0..k {
        r = pf.mul(&r, &pf.from_u64(n - i));
        r = pf.mul(&r, &pf.inv(&pf.from_u64(i + 1)));
    }
    r
}

impl QuarticData {
    pub fn new() -> Self {
        let pf = PrimeField::new(P);
        let mut coeff = [[[0u64; 5]; 5]; 5];
        for &((i, j, l), c) in &x_terms() {
            coeff[i as usize][j as usize][l as usize] = c % P;
        }
        let points = Self::enumerate_points(&pf, &coeff);
        let idx = points.iter().enumerate().map(|(i, p)| (*p, i)).collect();
        Self { pf, coeff, points, idx }
    }

    /// F at a projective point (zero-ness is representative-independent).
    /// Lattice coordinate of a rational point.
    pub fn index_of(&self, p: &XPoint) -> usize {
        *self.idx.get(p).expect("point not in X(F_47)")
    }

    pub fn eval_F(&self, pt: &XPoint) -> u64 {
        let mut acc = 0u64;
        for i in 0..=4 {
            for j in 0..=4 {
                for l in 0..=4 {
                    let c = self.coeff[i][j][l];
                    if c == 0 {
                        continue;
                    }
                    let t = self.pf.mul(
                        &self.pf.mul(&self.pf.mul(&self.pf.pow(&pt.0[0], i as u64), &self.pf.pow(&pt.0[1], j as u64)), &self.pf.pow(&pt.0[2], l as u64)),
                        &c,
                    );
                    acc = self.pf.add(&acc, &t);
                }
            }
        }
        acc
    }

    fn enumerate_points(pf: &PrimeField, coeff: &[[[u64; 5]; 5]; 5]) -> Vec<XPoint> {
        let mut pts: Vec<XPoint> = Vec::new();
        // Affine chart z = 1: for each x, the y-roots of F(x, y, 1).
        for x in 0..P {
            let mut yc = [0u64; 5];
            for j in 0..=4 {
                let mut acc = 0u64;
                for i in 0..=4 {
                    for l in 0..=4 {
                        if i + j + l != 4 {
                            continue;
                        }
                        let c = coeff[i][j][l];
                        if c == 0 {
                            continue;
                        }
                        acc = pf.add(&acc, &pf.mul(&pf.mul(&pf.pow(&x, i as u64), &c), &1));
                    }
                }
                yc[j] = acc;
            }
            for y in 0..P {
                let mut v = 0u64;
                for k in 0..=4 {
                    v = pf.add(&v, &pf.mul(&pf.pow(&y, k as u64), &yc[k as usize]));
                }
                if pf.is_zero(&v) {
                    pts.push(XPoint([x, y, 1]));
                }
            }
        }
        // Line at infinity z = 0: chart y = 1 (roots x of F(x,1,0)) plus
        // [1:0:0] iff the x^4 coefficient of F(x,y,0) vanishes.
        // F(x,1,0) = sum_{i+j=4} coeff[i][j][0] x^i: coefficient of x^i is coeff[i][4-i][0].
        let f_x1 = [coeff[0][4][0], coeff[1][3][0], coeff[2][2][0], coeff[3][1][0], coeff[4][0][0]];
        for x in 0..P {
            let mut v = 0u64;
            for k in 0..=4 {
                v = pf.add(&v, &pf.mul(&pf.pow(&x, k as u64), &f_x1[k as usize]));
            }
            if pf.is_zero(&v) {
                pts.push(XPoint([x, 1, 0]));
            }
        }
        if pf.is_zero(&coeff[4][0][0]) {
            pts.push(XPoint([1, 0, 0]));
        }
        pts.sort();
        pts.dedup();
        pts
    }

    /// The chart used at a point: (chart id, affine coordinates (a, b) of P
    /// in the chart, where the chart map sends (u, v) -> a point of P^2 with
    /// P at (u, v) = (0, 0)):
    /// - chart 0 (z = 1): (x, y, z) = (a + u, b + v, 1);
    /// - chart 1 (y = 1): (x, y, z) = (a + u, 1, v)  [points with y != 0];
    /// - chart 2 (x = 1): (x, y, z) = (1, a + v, u)  [points with x != 0 and y = 0].
    pub fn chart(&self, pt: &XPoint) -> (u8, u64, u64) {
        let pf = &self.pf;
        let [hx, hy, hz] = pt.0;
        if hz != 0 {
            let inv = pf.inv(&hz);
            (0, pf.mul(&hx, &inv), pf.mul(&hy, &inv))
        } else if hy != 0 {
            let inv = pf.inv(&hy);
            (1, pf.mul(&hx, &inv), 0)
        } else {
            // x != 0, y = 0, z arbitrary nonzero: scale x = 1.
            (2, hy, hz)
        }
    }

    /// F composed with the chart map: H[u^i v^j] for i + j <= 4.
    fn chart_poly(&self, pt: &XPoint, chart: (u8, u64, u64)) -> [[u64; 5]; 5] {
        let pf = &self.pf;
        let (chart_id, a, b) = chart;
        let mut H = [[0u64; 5]; 5];
        for i in 0..=4 {
            for j in 0..=4 {
                for l in 0..=4 {
                    if i + j + l != 4 {
                        continue;
                    }
                    let c = self.coeff[i][j][l];
                    if c == 0 {
                        continue;
                    }
                    // Substitutes per chart:
                    // chart 0: x = a+u, y = b+v, z = 1.
                    // chart 1: x = a+u, y = 1,   z = v.
                    // chart 2: x = 1,   y = a+v, z = u... wait: chart 2 map
                    // (x,y,z) = (1, a+v, u): then u = z, v = y - a.
                    match chart_id {
                        0 => {
                            // (a+u)^i (b+v)^j * 1^l
                            for ai in 0..=i {
                                let ca = binom(pf, i as u64, ai as u64);
                                let t0 = pf.mul(&ca, &pf.pow(&a, (i - ai) as u64));
                                for bj in 0..=j {
                                    let cb = binom(pf, j as u64, bj as u64);
                                    let t = pf.mul(&pf.mul(&t0, &cb), &pf.pow(&b, (j - bj) as u64));
                                    let t = pf.mul(&t, &c);
                                    H[ai as usize][bj as usize] = pf.add(&H[ai as usize][bj as usize], &t);
                                }
                            }
                        }
                        1 => {
                            // (a+u)^i * 1^j * v^l
                            for ai in 0..=i {
                                let ca = binom(pf, i as u64, ai as u64);
                                let t = pf.mul(&ca, &pf.pow(&a, (i - ai) as u64));
                                let t = pf.mul(&t, &c);
                                H[ai as usize][l as usize] = pf.add(&H[ai as usize][l as usize], &t);
                            }
                        }
                        _ => {
                            // 1^i * (a+v)^j * u^l
                            for bj in 0..=j {
                                let cb = binom(pf, j as u64, bj as u64);
                                let t0 = pf.mul(&cb, &pf.pow(&a, (j - bj) as u64));
                                let t = pf.mul(&t0, &c);
                                H[l as usize][bj as usize] = pf.add(&H[l as usize][bj as usize], &t);
                            }
                        }
                    }
                }
            }
        }
        H
    }

    /// Intersection multiplicity I_P(X, G) for the monomial G with exponent
    /// triple `gexp`, at the rational point P. None if G(P) != 0.
    pub fn multiplicity(&self, pt: &XPoint, gexp: (u64, u64, u64)) -> Option<u64> {
        let pf = &self.pf;
        let mut gv = pf.one();
        gv = pf.mul(&gv, &pf.pow(&pt.0[0], gexp.0));
        gv = pf.mul(&gv, &pf.pow(&pt.0[1], gexp.1));
        gv = pf.mul(&gv, &pf.pow(&pt.0[2], gexp.2));
        if !pf.is_zero(&gv) {
            return None;
        }
        let chart = self.chart(pt);
        let Gt = self.chart_poly_monomial(pt, chart, gexp);
        self.multiplicity_with_local(pt, &Gt)
    }

    /// Intersection multiplicity I_P(X, G) for a general form G given by its
    /// local table in the chart at P (as built by `chart_poly_monomial` or a
    /// caller's own chart composition). None if G(P) != 0 (the caller's
    /// responsibility: the power-series core assumes G(P) = 0).
    pub fn multiplicity_with_local(&self, pt: &XPoint, Gt: &[[u64; 5]; 5]) -> Option<u64> {
        let pf = &self.pf;
        let mut Gt = *Gt;
        let chart = self.chart(pt);
        let mut H = self.chart_poly(pt, chart);
        let flip = if !pf.is_zero(&H[0][1]) {
            false // branch v = phi(u)
        } else {
            assert!(!pf.is_zero(&H[1][0]), "singular point at {pt:?}");
            true // branch u = psi(v)
        };
        if flip {
            // H(psi(v), v) = sum H[i][j] psi^i v^j = sum H^T[a][b] v^a psi^b:
            // with (v as "u", psi as "phi") and the transposed tables this is
            // the standard form.
            for i in 0..5 {
                for j in (i + 1)..5 {
                    let t = H[i][j];
                    H[i][j] = H[j][i];
                    H[j][i] = t;
                }
            }
            for i in 0..5 {
                for j in (i + 1)..5 {
                    let t = Gt[i][j];
                    Gt[i][j] = Gt[j][i];
                    Gt[j][i] = t;
                }
            }
        }
        let k = 20usize;
        let mut c = vec![0u64; k];
        let mut phi_pows = vec![vec![0u64; k]; 5];
        phi_pows[0][0] = 1;
        for s in 1..k {
            // phi^m coefficients at order s for m >= 2 from known c_q (q < s);
            // the q = s term vanishes (phi^{m-1} has order >= 1).
            for m in 2..=4 {
                let mut acc2 = 0u64;
                for q in 1..s {
                    if s - q < k {
                        acc2 = pf.add(&acc2, &pf.mul(&c[q], &phi_pows[m - 1][s - q]));
                    }
                }
                phi_pows[m][s] = acc2;
            }
            // Coefficient of u^s in H(u, phi(u)), excluding the linear term
            // H[0][1]*c[s] (phi_pows[1][s] still 0):
            let mut acc = 0u64;
            for i in 0..=s.min(4) {
                for j in 0..=4 {
                    if H[i][j] == 0 {
                        continue;
                    }
                    let n = s - i;
                    let cv = if j == 0 {
                        if n == 0 { 1 } else { 0 }
                    } else if n < k {
                        phi_pows[j][n]
                    } else {
                        0
                    };
                    if cv != 0 {
                        acc = pf.add(&acc, &pf.mul(&H[i][j], &cv));
                    }
                }
            }
            // acc + H[0][1]*c[s] = 0  =>  c[s] = -acc / H[0][1].
            c[s] = pf.mul(&pf.neg(&acc), &pf.inv(&H[0][1]));
            phi_pows[1][s] = c[s];
        }
        // Order of vanishing of G(u, phi(u)).
        for s in 0..k {
            let mut acc = 0u64;
            for i in 0..=s.min(4) {
                for j in 0..=4 {
                    if Gt[i][j] == 0 {
                        continue;
                    }
                    let n = s - i;
                    let cv = if j == 0 {
                        if n == 0 { 1 } else { 0 }
                    } else if n < k {
                        phi_pows[j][n]
                    } else {
                        0
                    };
                    if cv != 0 {
                        acc = pf.add(&acc, &pf.mul(&Gt[i][j], &cv));
                    }
                }
            }
            if !pf.is_zero(&acc) {
                return Some(s as u64);
            }
        }
        Some(0) // G(u, phi(u)) = 0 mod u^k: multiplicity >= k (shouldn't happen)
    }

    /// A monomial composed with the chart map: local coefficients.
    fn chart_poly_monomial(&self, pt: &XPoint, chart: (u8, u64, u64), gexp: (u64, u64, u64)) -> [[u64; 5]; 5] {
        let pf = &self.pf;
        let (chart_id, a, b) = chart;
        let (gx, gy, gz) = gexp;
        let mut Gt = [[0u64; 5]; 5];
        match chart_id {
            0 => {
                // x = a+u, y = b+v, z = 1: G = (a+u)^gx (b+v)^gy.
                for i in 0..=gx {
                    let ci = binom(pf, gx, i as u64);
                    let t1 = pf.mul(&ci, &pf.pow(&a, gx - i as u64));
                    if t1 == 0 {
                        continue;
                    }
                    for j in 0..=gy {
                        let cj = binom(pf, gy, j as u64);
                        let t = pf.mul(&pf.mul(&t1, &cj), &pf.pow(&b, gy - j as u64));
                        Gt[i as usize][j as usize] = pf.add(&Gt[i as usize][j as usize], &t);
                    }
                }
            }
            1 => {
                // x = a+u, y = 1, z = v: G = (a+u)^gx * v^gz.
                for i in 0..=gx {
                    let ci = binom(pf, gx, i as u64);
                    let t = pf.mul(&ci, &pf.pow(&a, gx - i));
                    Gt[i as usize][gz as usize] = pf.add(&Gt[i as usize][gz as usize], &t);
                }
            }
            _ => {
                // x = 1, y = a+v, z = u: G = (a+v)^gy * u^gz.
                for j in 0..=gy {
                    let cj = binom(pf, gy, j as u64);
                    let t = pf.mul(&cj, &pf.pow(&a, gy - j));
                    Gt[gz as usize][j as usize] = pf.add(&Gt[gz as usize][j as usize], &t);
                }
            }
        }
        Gt
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn x_has_41_rational_points() {
        let qd = QuarticData::new();
        assert_eq!(qd.points.len(), 41, "got {}", qd.points.len());
        for p in &qd.points {
            assert!(qd.pf.is_zero(&qd.eval_F(p)), "F({p:?}) != 0");
        }
    }

    #[test]
    fn basis4_dimension_check() {
        assert_eq!(BASIS4.len(), 4 * 4 - 2, "h^0(O(4H)) = 14");
    }

    #[test]
    fn multiplicity_at_a_simple_point() {
        // Data-driven: find a (point, basis monomial) pair with a rational
        // zero; the multiplicity machinery must return >= 1 there and None
        // off the zero locus; at least one simple (multiplicity 1) rational
        // zero must exist for a general monomial at a general point.
        let qd = QuarticData::new();
        let mut found_any = false;
        let mut found_simple = false;
        for p in &qd.points {
            for &g in &BASIS4 {
                match qd.multiplicity(p, g) {
                    Some(m) => {
                        assert!(m >= 1, "multiplicity {m} at {p:?} for {g:?}");
                        found_any = true;
                        if m == 1 {
                            found_simple = true;
                        }
                    }
                    None => {
                        // G(P) != 0: consistent (checked inside).
                    }
                }
            }
        }
        assert!(found_any, "no rational zero of any basis monomial on X(F_47)");
        assert!(found_simple, "no simple rational zero found");
    }

    #[test]
    fn multiplicity_bezout_bound() {
        // For each basis monomial G: sum over rational points of I_P(X, G)
        // <= 16 (Bézout: deg 4 * deg 4). The rest of the zeros are
        // non-rational (this is the experiment's point).
        let qd = QuarticData::new();
        for &g in &BASIS4 {
            let mut total = 0u64;
            for p in &qd.points {
                if let Some(m) = qd.multiplicity(p, g) {
                    total += m;
                }
            }
            assert!(total <= 16, "Bézout violated for {g:?}: {total}");
        }
    }
}
