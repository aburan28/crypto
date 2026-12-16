//! A short certificate over the base field, independent of Cantor arithmetic.
//! For the 16 positive terms D and compact degree-four E, find a function
//! (a+bY)/A_E with divisor D - E - 6H, H the fibre above infinity.
use crate::{field::*, poly::*, residue::*};

pub struct Function {
    pub a: Poly,
    pub b: Poly,
}
impl Function {
    pub fn valid(&self, r: &Poly, d: &Divisor, e: &Divisor) -> bool {
        let a = &self.a;
        let b = &self.b;
        let norm = a.pow(2).sub(&b.pow(2).mul(r));
        let target = d.a.mul(&e.a);
        a.0.len() <= 11
            && b.0.len() <= 6
            && a.sigma() == *a
            && b.sigma() == *b
            && d.a.degree() == 16
            && e.a.degree() == 4
            && target.squarefree()
            && norm != Poly::zero()
            && norm.monic() == target
            && a.add(&b.mul(&d.b)).rem(&d.a) == Poly::zero()
            && a.sub(&b.mul(&e.b)).rem(&e.a) == Poly::zero()
    }
}

pub fn certificate(r: &Poly, d: &Divisor, e: &Divisor) -> Function {
    let conjugate = Divisor {
        a: e.a.clone(),
        b: e.b.scale(-O),
    };
    let both = d
        .join(&conjugate)
        .expect("the two supports must be disjoint");
    // For b of degree at most five, a=-b*both.b modulo both.a is unique.
    // Kill coefficients 11 through 19 of a by row reduction.
    let v = poly(&[Z, O]);
    let mut rows = [[Z; 6]; 9];
    for j in 0..6 {
        let term = v.pow(j).mul(&both.b).rem(&both.a);
        for (i, row) in rows.iter_mut().enumerate() {
            row[j] = term.coeff(i + 11)
        }
    }
    let mut pivots = vec![];
    for j in 0..6 {
        let i = pivots.len();
        let Some(k) = (i..rows.len()).find(|&k| rows[k][j] != Z) else {
            continue;
        };
        rows.swap(i, k);
        let inv = rows[i][j].inv();
        rows[i] = rows[i].map(|x| x * inv);
        let pivot = rows[i];
        for (k, row) in rows.iter_mut().enumerate() {
            if i == k {
                continue;
            }
            let t = row[j];
            for (x, y) in row.iter_mut().zip(pivot) {
                *x = *x - t * y
            }
        }
        pivots.push(j);
    }
    assert_eq!(pivots.len(), 5);
    let free = (0..6).find(|j| !pivots.contains(j)).unwrap();
    let mut coeff = [Z; 6];
    coeff[free] = O;
    for (i, &j) in pivots.iter().enumerate() {
        coeff[j] = -rows[i][free]
    }
    let b = poly(&coeff);
    let a = b.mul(&both.b).scale(-O).rem(&both.a);
    let result = Function { a, b };
    assert!(result.valid(r, d, e));
    result
}
