//! Geometric two-torsion via the ten branch points. The bit with
//! index 0 is W. The complement ambiguity is removed by excluding bit 9.
use crate::{field::*, model::*, poly::*};
pub const ALL: u16 = (1 << 10) - 1;
pub type Matrix = [u8; 8];

pub fn lift(b: u8) -> u16 {
    (u16::from(b) << 1) | (b.count_ones() as u16 & 1)
}
pub fn class(s: u16) -> u8 {
    assert!(s <= ALL && s.count_ones().is_multiple_of(2));
    let small = if s & (1 << 9) != 0 { s ^ ALL } else { s };
    (small >> 1) as u8
}
fn indices(s: u16) -> impl Iterator<Item = usize> {
    (0..10).filter(move |i| s & (1 << i) != 0)
}
pub fn apply(cols: &Matrix, x: u8) -> u8 {
    indices(u16::from(x)).fold(0, |v, i| v ^ cols[i])
}
pub fn columns(f: impl Fn(u8) -> u8) -> Matrix {
    std::array::from_fn(|i| f(1 << i))
}
pub fn sigma_a(x: u8) -> u8 {
    x.rotate_left(2)
}
pub fn pairing_a(x: u8, y: u8) -> u32 {
    // Swap the two basis vectors in each factor for the symplectic form.
    (x & (((y & 0x55) << 1) | ((y & 0xaa) >> 1))).count_ones() & 1
}
pub fn pairing_b(x: u8, y: u8) -> u32 {
    (lift(x) & lift(y)).count_ones() & 1
}

pub struct Geometry {
    pub roots: [K; 10],
    pub perm: [usize; 10],
    pub pull: Matrix,
    pub push: Matrix,
    pub sigma: Matrix,
    pub values: [u8; 10],
    pub fibres: [[u16; 4]; 4],
}
fn conjugate<T>(mut x: T, i: usize, f: impl Fn(&T) -> T) -> T {
    for _ in 0..i {
        x = f(&x)
    }
    x
}
pub fn permute(perm: &[usize; 10], s: u16) -> u16 {
    indices(s).fold(0, |t, i| t | (1 << perm[i]))
}

// At an elliptic branch value (including O) the divisor on the
// coordinate line pulls back to twice the geometric fibre. Simple
// branch roots contribute one point. Doubled nonbranch roots give pairs.
fn fibre(m: &Model, roots: &[K; 10], p: &Poly) -> u16 {
    assert_eq!(p.degree(), 4);
    let a = p.monic();
    let branch = a.xgcd(&m.r).0;
    let rest = a.exact(&branch);
    assert!(rest.coprime(&m.r));
    let double = rest.xgcd(&derivative(&rest)).0;
    assert_eq!(rest, double.pow(2));
    assert!(double.squarefree());
    let mask: u16 = (0..10)
        .filter(|&i| branch.eval(roots[i]) == Z)
        .fold(0, |s, i| s | (1 << i));
    assert_eq!(branch.degree(), mask.count_ones() as usize);
    mask
}

impl Geometry {
    pub fn new(m: &Model) -> Self {
        let roots: [K; 10] = K::all()
            .filter(|&x| m.r.eval(x) == Z)
            .collect::<Vec<_>>()
            .try_into()
            .unwrap();
        assert_eq!(&roots[..2], &[W, OTHER]);
        let perm = roots.map(|x| roots.iter().position(|&y| x.sigma() == y).unwrap());
        let sigma = columns(|x| class(permute(&perm, lift(x))));
        let base = [Field(2990), Field(5394), Field(11930)];
        let mut pull = [0; 8];
        let mut values = [0; 10];
        let mut fibres = [[0; 4]; 4];
        for i in 0..4 {
            let n = conjugate(m.n.clone(), i, Poly::sigma);
            let j = conjugate(m.j.clone(), i, Poly::sigma);
            let e = conjugate(m.e.clone(), i, Poly::sigma);
            let roots_e = base.map(|x| conjugate(x, i, |x| x.sigma()));
            assert!(roots_e.iter().all(|&x| e.eval(x) == Z));
            let mut sets = [0; 4];
            sets[0] = fibre(m, &roots, &j);
            for (k, x) in roots_e.iter().enumerate() {
                sets[k + 1] = fibre(m, &roots, &n.sub(&j.scale(*x)));
            }
            assert_eq!(sets[0], 3);
            pull[2 * i] = class(sets[1] ^ sets[0]);
            pull[2 * i + 1] = class(sets[2] ^ sets[0]);
            assert_eq!(class(sets[3] ^ sets[0]), pull[2 * i] ^ pull[2 * i + 1]);
            fibres[i] = sets;

            // Direct images computed by evaluating the rational function.
            // No transpose and no access to the pullback masks.
            for (k, &v) in roots.iter().enumerate() {
                let den = j.eval(v);
                let code = if den == Z {
                    assert_ne!(n.eval(v), Z);
                    0
                } else {
                    let x = n.eval(v) * den.inv();
                    (1 + roots_e.iter().position(|&t| t == x).unwrap()) as u8
                };
                values[k] |= code << (2 * i);
            }
        }
        let image = |s| indices(s).fold(0, |v, i| v ^ values[i]);
        assert_eq!(image(ALL), 0);
        let push = columns(|x| image(lift(x)));
        for x in 0..=255 {
            assert_eq!(class(lift(x)), x);
            assert_eq!(class(lift(x) ^ ALL), x);
            assert_eq!(class(permute(&perm, lift(x) ^ ALL)), apply(&sigma, x));
            assert_eq!(image(lift(x) ^ ALL), apply(&push, x));
        }
        Self {
            roots,
            perm,
            pull,
            push,
            sigma,
            values,
            fibres,
        }
    }
}
