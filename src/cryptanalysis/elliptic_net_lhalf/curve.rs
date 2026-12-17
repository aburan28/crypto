//! Long Weierstrass curves over any [`Field`], in every characteristic.
//!
//! `y^2 + a1 xy + a3 y = x^3 + a2 x^2 + a4 x + a6`, written `L(x) = a1 x + a3`
//! and `N(x) = x^3 + a2 x^2 + a4 x + a6` as in Section 3 of the preprint.  The
//! group law below is the chord-and-tangent rule and needs no case split for
//! characteristics two or three: a point with `Z = 2y + L(x) = 0` is its own
//! negative, and doubling it returns the identity.

use super::field::Field;

/// Affine point; `None` is the identity `O`.
pub type Point<F> = Option<(F, F)>;

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Curve<F: Field> {
    pub a1: F,
    pub a2: F,
    pub a3: F,
    pub a4: F,
    pub a6: F,
}

/// `b2, b4, b6, b8` of the long Weierstrass equation.
pub fn b_invariants<F: Field>(c: &[F; 5]) -> [F; 4] {
    let [a1, a2, a3, a4, a6] = c;
    let two = a1.of_i64(2);
    let four = two.square();
    let b2 = a1.square().add(&four.mul(a2));
    let b4 = two.mul(a4).add(&a1.mul(a3));
    let b6 = a3.square().add(&four.mul(a6));
    let b8 = a1
        .square()
        .mul(a6)
        .add(&four.mul(a2).mul(a6))
        .sub(&a1.mul(a3).mul(a4))
        .add(&a2.mul(&a3.square()))
        .sub(&a4.square());
    [b2, b4, b6, b8]
}

/// Discriminant `-b2^2 b8 - 8 b4^3 - 27 b6^2 + 9 b2 b4 b6`; zero exactly for
/// singular equations, in every characteristic.
pub fn discriminant<F: Field>(c: &[F; 5]) -> F {
    let [b2, b4, b6, b8] = b_invariants(c);
    let ctx = &c[0];
    let t1 = b2.square().mul(&b8);
    let t2 = b4.square().mul(&b4).mul_i64(8);
    let t3 = b6.square().mul_i64(27);
    let t4 = b2.mul(&b4).mul(&b6).mul_i64(9);
    ctx.zero().sub(&t1).sub(&t2).sub(&t3).add(&t4)
}

impl<F: Field> Curve<F> {
    /// The smooth curve with coefficients `[a1, a2, a3, a4, a6]`; `None` if
    /// the equation is singular.
    pub fn new(coeffs: [F; 5]) -> Option<Self> {
        if discriminant(&coeffs).is_zero() {
            return None;
        }
        let [a1, a2, a3, a4, a6] = coeffs;
        Some(Self { a1, a2, a3, a4, a6 })
    }

    pub fn coeffs(&self) -> [F; 5] {
        [
            self.a1.clone(),
            self.a2.clone(),
            self.a3.clone(),
            self.a4.clone(),
            self.a6.clone(),
        ]
    }

    /// `L(x) = a1 x + a3`.
    pub fn ell(&self, x: &F) -> F {
        self.a1.mul(x).add(&self.a3)
    }
    /// `N(x) = x^3 + a2 x^2 + a4 x + a6`.
    pub fn rhs(&self, x: &F) -> F {
        let x2 = x.square();
        x2.mul(x)
            .add(&self.a2.mul(&x2))
            .add(&self.a4.mul(x))
            .add(&self.a6)
    }
    /// `[w^d] N(x + w)` for the cubic `N`; zero for `d > 3`.
    pub fn rhs_shift_coeff(&self, x: &F, d: usize) -> F {
        let x2 = x.square();
        match d {
            0 => self.rhs(x),
            1 => x2.mul_i64(3).add(&self.a2.mul(x).mul_i64(2)).add(&self.a4),
            2 => x.mul_i64(3).add(&self.a2),
            3 => self.a6.one(),
            _ => self.a6.zero(),
        }
    }
    /// `Z(x, y) = 2y + L(x)`; nonzero exactly off the 2-torsion.
    pub fn zval(&self, x: &F, y: &F) -> F {
        y.add(y).add(&self.ell(x))
    }

    pub fn on_curve(&self, pt: &Point<F>) -> bool {
        match pt {
            None => true,
            Some((x, y)) => y.square().add(&self.ell(x).mul(y)) == self.rhs(x),
        }
    }

    pub fn neg(&self, pt: &Point<F>) -> Point<F> {
        pt.as_ref()
            .map(|(x, y)| (x.clone(), y.neg().sub(&self.ell(x))))
    }

    pub fn add(&self, p: &Point<F>, q: &Point<F>) -> Point<F> {
        let (x1, y1) = match p {
            Some(pt) => pt,
            None => return q.clone(),
        };
        let (x2, y2) = match q {
            Some(pt) => pt,
            None => return p.clone(),
        };
        let lambda = if x1 == x2 {
            // Same abscissa: either the same point (tangent) or negatives.
            let z = self.zval(x1, y1);
            if z.is_zero() || y1 != y2 {
                return None;
            }
            let num = x1
                .square()
                .mul_i64(3)
                .add(&self.a2.mul(x1).mul_i64(2))
                .add(&self.a4)
                .sub(&self.a1.mul(y1));
            num.div(&z)
        } else {
            y2.sub(y1).div(&x2.sub(x1))
        };
        let x3 = lambda
            .square()
            .add(&self.a1.mul(&lambda))
            .sub(&self.a2)
            .sub(x1)
            .sub(x2);
        let y3 = lambda
            .mul(&x1.sub(&x3))
            .sub(y1)
            .sub(&self.a1.mul(&x3))
            .sub(&self.a3);
        Some((x3, y3))
    }

    pub fn mul(&self, mut k: i64, pt: &Point<F>) -> Point<F> {
        if k < 0 {
            return self.mul(-k, &self.neg(pt));
        }
        let mut result: Point<F> = None;
        let mut addend = pt.clone();
        while k > 0 {
            if k & 1 == 1 {
                result = self.add(&result, &addend);
            }
            k >>= 1;
            if k > 0 {
                addend = self.add(&addend, &addend);
            }
        }
        result
    }

    pub fn mul_u64(&self, k: u64, pt: &Point<F>) -> Point<F> {
        let mut result: Point<F> = None;
        let mut addend = pt.clone();
        let mut k = k;
        while k > 0 {
            if k & 1 == 1 {
                result = self.add(&result, &addend);
            }
            k >>= 1;
            if k > 0 {
                addend = self.add(&addend, &addend);
            }
        }
        result
    }

    /// `#E(F)` by enumerating abscissae: `1 + sum_x` of the number of roots of
    /// `y^2 + L(x) y = N(x)`.  Odd characteristic uses `L^2 + 4N` and its
    /// quadratic character; characteristic two uses the absolute trace of
    /// `N / L^2`.  Exact, and linear in `q` (a toy substitute for Schoof).
    pub fn count_points(&self) -> u64 {
        let ctx = &self.a1;
        let size = ctx.size();
        let char2 = ctx.characteristic() == 2;
        let exponent = (size - 1) / 2;
        let mut total = 1u64;
        for index in 0..size {
            let x = ctx.element(index);
            let l = self.ell(&x);
            let n = self.rhs(&x);
            if char2 {
                if l.is_zero() {
                    // y^2 = N has the single (double) root N^{2^{m-1}}.
                    total += 1;
                } else if let Some(il2) = l.inv().map(|il| il.square()) {
                    if absolute_trace(&n.mul(&il2)) == 0 {
                        total += 2;
                    }
                }
            } else {
                let four = ctx.of_i64(4);
                let d = l.square().add(&n.mul(&four));
                if d.is_zero() {
                    total += 1;
                } else if d.pow(exponent) == ctx.one() {
                    total += 2;
                }
            }
        }
        total
    }
}

/// `c + c^2 + c^4 + ... + c^{2^{m-1}}` for `c` in a field of characteristic
/// two, as an integer in `{0, 1}`.
pub fn absolute_trace<F: Field>(c: &F) -> u64 {
    let mut acc = c.clone();
    let mut power = c.clone();
    for _ in 1..c.degree().max(1) {
        power = power.square();
        acc = acc.add(&power);
    }
    acc.to_i64().unwrap_or(0) as u64
}
