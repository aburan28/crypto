//! Construct a quadratic root of the identity from B and the full
//! quotient action, then adjust it by the binary preimage.
use crate::{
    ambient::{self, plus},
    binary::*,
    cross,
    operator::Target,
    points::*,
    shear, witness, Case,
};
pub fn norm(k: u32, n: usize, p: &Action) -> u32 {
    plus(k, alpha(k, n, p))
}
pub fn anchor(defect: u32, u: u32, space: &Space, basis: &Basis, p: &Action) -> u32 {
    let n = space.n;
    let mut start = 0;
    // The sole potentially odd coordinate is the long diagonal.
    if n == 3 {
        start = u32::from(cross::entry(defect, n, 0, 0) / 2);
    }
    for i in 0..n {
        for j in i + 1..n {
            let a = cross::entry(defect, n, i, j);
            assert_eq!(a % 2, 0);
            start |= u32::from(a) << (2 * (n * i + j));
        }
    }
    assert_eq!(shear::sym(start, n), defect);
    let error = plus(norm(start, n, p), u);
    assert!(space.test(error).hit());
    let k = plus(start, basis.preimage(error).unwrap());
    assert_eq!(shear::sym(k, n), defect);
    assert_eq!(norm(k, n, p), u);
    k
}
pub fn fourth(c: &Chart, b: &ambient::Matrix, t: &Table) -> u32 {
    let n = c.q.len();
    let mut out = 0;
    for (i, &x) in c.q.iter().enumerate() {
        let z = add(power(&t.f, x, 4), add(x, twice(x)));
        for (j, &y) in c.q.iter().enumerate() {
            out |= u32::from(ambient::value(b, z, y)) << (2 * (n * i + j));
        }
    }
    assert_eq!(out, 2);
    out
}
pub fn verify(c: &Case, k: u32, t: u32, target: &Target) -> usize {
    let n = c.space.n;
    assert_eq!(shear::sym(k, n), c.defect);
    assert_eq!(norm(k, n, c.p), t);
    let h = witness::hom(&c.row.chart, c.matrix, k);
    let g = witness::operator(&c.row.chart, &c.data.tr, 2, &h);
    let dual = witness::operator(&c.row.dual, &c.data.du, 2, &c.data.mapped(&h));
    assert!(ambient::preserves(
        &c.form,
        &BASIS.map(|x| g[x as usize]),
        1
    ));
    let mut trivial = true;
    for x in 0..256 {
        assert_eq!(g[g[x] as usize], target.tr[x]);
        assert_eq!(dual[dual[x] as usize], target.du[x]);
        assert_eq!(dual[c.data.phi[x] as usize], c.data.phi[g[x] as usize]);
        trivial &= g[x] == x as u8;
    }
    if trivial {
        1
    } else if target.size == 1 {
        2
    } else {
        4
    }
}
