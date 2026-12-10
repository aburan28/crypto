use crate::cubic::Cubic;
use crate::field::Field;
use crate::linalg::{mat_vec, nullspace};

#[derive(Clone, Debug)]
pub struct Net {
    pub basis: [Cubic; 3],
}

impl Net {
    pub fn from_points(f: Field, points: &[[u64; 3]]) -> Result<Self, String> {
        if points.len() != 7 {
            return Err("the net fixture requires exactly seven base points".into());
        }
        check_general_position(f, points)?;
        let matrix: Vec<Vec<u64>> = points
            .iter()
            .map(|&p| cubic_monomials(f, p).to_vec())
            .collect();
        let ns = nullspace(f, &matrix)?;
        if ns.len() != 3 {
            return Err(format!("base points give nullity {}, expected 3", ns.len()));
        }
        let mut basis = [Cubic::zero(f); 3];
        for i in 0..3 {
            basis[i] = Cubic::new(f, ns[i].clone().try_into().unwrap());
        }
        Ok(Self { basis })
    }

    pub fn eval_vector(&self, q: [u64; 3]) -> [u64; 3] {
        [
            self.basis[0].eval(q),
            self.basis[1].eval(q),
            self.basis[2].eval(q),
        ]
    }

    /// Deterministic kernel basis for evaluation at Q.  The two returned cubics
    /// span the point-selected pencil.
    pub fn pencil(&self, q: [u64; 3]) -> Result<[Cubic; 2], String> {
        let v = self.eval_vector(q);
        if v == [0; 3] {
            return Err("point lies in the entire net; pencil is degenerate".into());
        }
        let f = self.basis[0].f;
        let (k1, k2) = if v[0] != 0 {
            ([f.neg(v[1]), v[0], 0], [f.neg(v[2]), 0, v[0]])
        } else if v[1] != 0 {
            ([v[1], f.neg(v[0]), 0], [0, f.neg(v[2]), v[1]])
        } else {
            ([0, v[2], f.neg(v[1])], [v[2], 0, f.neg(v[0])])
        };
        let a = combine_net(&self.basis, &k1);
        let b = combine_net(&self.basis, &k2);
        if a.eval(q) != 0 || b.eval(q) != 0 {
            return Err("internal pencil membership failure".into());
        }
        Ok([a, b])
    }
}

fn combine_net(basis: &[Cubic; 3], coefficients: &[u64; 3]) -> Cubic {
    basis[0]
        .scale(coefficients[0])
        .add(&basis[1].scale(coefficients[1]))
        .add(&basis[2].scale(coefficients[2]))
}

pub fn cubic_monomials(f: Field, p: [u64; 3]) -> [u64; 10] {
    let [x, y, z] = p;
    let x2 = f.mul(x, x);
    let y2 = f.mul(y, y);
    let z2 = f.mul(z, z);
    [
        f.mul(x2, x),
        f.mul(y2, y),
        f.mul(z2, z),
        f.mul(x2, y),
        f.mul(x2, z),
        f.mul(x, y2),
        f.mul(y2, z),
        f.mul(x, z2),
        f.mul(y, z2),
        f.mul(f.mul(x, y), z),
    ]
}

pub fn check_general_position(f: Field, points: &[[u64; 3]]) -> Result<(), String> {
    for i in 0..points.len() {
        for j in i + 1..points.len() {
            for k in j + 1..points.len() {
                let line = cross(f, points[i], points[j]);
                if dot(f, line, points[k]) == 0 {
                    return Err(format!("base points {i},{j},{k} are collinear"));
                }
            }
        }
    }
    // Seven points: check every six-subset for a shared conic.  Five rows fix
    // a conic up to scale; evaluate its nullspace on the sixth point.
    for omitted in 0..points.len() {
        let six: Vec<[u64; 3]> = points
            .iter()
            .enumerate()
            .filter(|(i, _)| *i != omitted)
            .map(|(_, &p)| p)
            .collect();
        for conic_omitted in 0..6 {
            let five: Vec<Vec<u64>> = six
                .iter()
                .enumerate()
                .filter(|(i, _)| *i != conic_omitted)
                .map(|(_, &p)| quadratic_monomials(f, p).to_vec())
                .collect();
            let ns = nullspace(f, &five)?;
            let sixth = six[conic_omitted];
            let mon = quadratic_monomials(f, sixth);
            for conic in ns {
                if dot(f, conic, mon) == 0 {
                    return Err("six base points lie on a conic".into());
                }
            }
        }
    }
    Ok(())
}

fn quadratic_monomials(f: Field, p: [u64; 3]) -> [u64; 6] {
    let [x, y, z] = p;
    [
        f.mul(x, x),
        f.mul(y, y),
        f.mul(z, z),
        f.mul(x, y),
        f.mul(x, z),
        f.mul(y, z),
    ]
}

fn cross(f: Field, a: [u64; 3], b: [u64; 3]) -> [u64; 3] {
    [
        f.sub(f.mul(a[1], b[2]), f.mul(a[2], b[1])),
        f.sub(f.mul(a[2], b[0]), f.mul(a[0], b[2])),
        f.sub(f.mul(a[0], b[1]), f.mul(a[1], b[0])),
    ]
}

fn dot(f: Field, a: impl Into<Vec<u64>>, b: impl Into<Vec<u64>>) -> u64 {
    let a = a.into();
    let b = b.into();
    mat_vec(f, &[a], &b).unwrap()[0]
}
