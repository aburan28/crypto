//! Increment 4a — `theta_squares`: the theta-square products of the model
//! builder, natively (fpquartic.py:224).
//!
//! For the 8 Weierstrass values `es` (roots.rs: es_values), the 28 fourth
//! roots `rho_ij = (es[j] - es[i])^{1/4}` (double Tonelli-Shanks square
//! roots — both exist for every `d in F_{p^7}*` in `F_{p^28}`:
//! `d^{(p^28-1)/4} = (d^{(p^7-1)/4})^S = 1` with `S = p^21+p^14+p^7+1 = 0
//! mod 4`, so the first square root is itself a square), and the powers
//! `zp[k] = z8^k` (k = 0..7), each frozen product identity
//!
//!   Theta[(a, b1, b2)] = sum_k zp[k] * prod_idx rho[idx]^{v[idx]}
//!
//! (106 identities from `formulas/prod_001000.json`) is evaluated in the
//! tower. The root choices are arbitrary (the study verified the final
//! statistic is invariant under re-choices; the sign patterns that matter
//! are fixed later by the Riemann relations in `individual_thetas`).
//!
//! Consistency check (test): with `Theta[(a,b1,b2)] = theta[a;b1]*theta[a;b2]`,
//! every off-diagonal product must satisfy
//! `Theta[(a,b1,b2)]^2 = Theta[(a,b1,b1)] * Theta[(a,b2,b2)]` whenever the
//! two diagonal products are among the 106 — a real algebraic check that the
//! table + rho computation is mutually consistent.

use crate::ff::Field;
use crate::tables::{ThetaTables, formulas_dir, load};
use crate::tower::{El, Tower};

/// Fourth root by double Tonelli-Shanks square root (both exist for
/// nonzero `d` in the tower over `F_{p^7}`; see module docs).
pub fn fourth_root(t: &Tower, d: &El) -> El {
    assert!(!t.is_zero(d), "fourth root of zero");
    let s1 = t.sqrt(d).expect("sqrt of a square");
    t.sqrt(&s1).expect("second sqrt")
}

/// One evaluated theta-square product.
#[derive(Clone, Debug)]
pub struct ThetaSquare {
    pub a: [usize; 3],
    pub b1: [usize; 3],
    pub b2: [usize; 3],
    pub value: El,
}

/// Evaluate all 106 theta-square products for the given `es` values.
pub fn theta_squares(t: &Tower, tables: &ThetaTables, es: &[El]) -> Vec<ThetaSquare> {
    assert_eq!(es.len(), 8, "es must hold the 8 Weierstrass values");
    let rho: Vec<El> = tables
        .pairs
        .iter()
        .map(|&(i, j)| {
            assert!(i < 8 && j < 8, "pair index out of range");
            fourth_root(t, &t.sub(&es[j], &es[i]))
        })
        .collect();
    let mut zp = vec![t.one()];
    for _ in 0..7 {
        zp.push(t.mul(zp.last().unwrap(), t.z8()));
    }
    let mut out = Vec::with_capacity(tables.products.len());
    for p in &tables.products {
        let mut acc = t.zero();
        for (k, v) in &p.terms {
            assert!(*k < 8, "z8 power {k} out of range");
            assert_eq!(v.len(), rho.len(), "exponent vector length");
            let mut term = zp[*k].clone();
            for (idx, &e) in v.iter().enumerate() {
                if e != 0 {
                    term = t.mul(&term, &t.pow(&rho[idx], e as u64));
                }
            }
            acc = t.add(&acc, &term);
        }
        out.push(ThetaSquare { a: p.a, b1: p.b1, b2: p.b2, value: acc });
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::roots::es_values;
    use std::sync::OnceLock;

    fn ctx() -> (&'static Tower, &'static ThetaTables, Vec<El>) {
        static T: OnceLock<(Tower, ThetaTables, Vec<El>)> = OnceLock::new();
        let (t, tables, es) = T.get_or_init(|| {
            let t = Tower::new();
            let tables = load(&formulas_dir()).expect("load tables");
            let es = es_values(&t, 4);
            (t, tables, es)
        });
        (t, tables, es.clone())
    }

    #[test]
    fn evaluates_all_106_products() {
        let (t, tables, es) = ctx();
        let sq = theta_squares(t, tables, &es);
        assert_eq!(sq.len(), 106);
        assert_eq!(sq.len(), tables.products.len());
        // Non-degenerate: not all zero (a vanishing even theta would mean a
        // hyperelliptic codomain — not this instance, label "Jacobian").
        let zeros = sq.iter().filter(|s| t.is_zero(&s.value)).count();
        assert!(zeros < sq.len(), "all theta squares vanish");
    }

    #[test]
    fn off_diagonal_square_consistency() {
        let (t, tables, es) = ctx();
        let sq = theta_squares(t, tables, &es);
        let key = |s: &ThetaSquare| (s.a, s.b1, s.b2);
        let mut map = std::collections::HashMap::new();
        for s in &sq {
            map.insert(key(s), s.value.clone());
        }
        let mut checked = 0;
        for s in &sq {
            if s.b1 == s.b2 {
                continue;
            }
            let d1 = map.get(&(s.a, s.b1, s.b1.clone()));
            let d2 = map.get(&(s.a, s.b2, s.b2.clone()));
            if let (Some(d1), Some(d2)) = (d1, d2) {
                // Theta[(a,b1,b2)]^2 = Theta[(a,b1,b1)] * Theta[(a,b2,b2)].
                let lhs = t.mul(&s.value, &s.value);
                let rhs = t.mul(d1, d2);
                assert_eq!(lhs, rhs, "square identity failed for {:?}", key(s));
                checked += 1;
            }
        }
        assert!(checked > 0, "no off-diagonal square checks fired — weak test");
        println!("square-identity checks fired: {checked}");
    }
}
