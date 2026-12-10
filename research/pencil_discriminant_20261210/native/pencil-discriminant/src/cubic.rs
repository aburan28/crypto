use crate::field::Field;
use crate::linalg::determinant;

/// Monomial order: x^3, y^3, z^3, x^2 y, x^2 z, x y^2, y^2 z,
/// x z^2, y z^2, x y z.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Cubic {
    pub f: Field,
    pub c: [u64; 10],
}

/// Quadratic order: x^2, y^2, z^2, x y, x z, y z.
pub type Quadratic = [u64; 6];
/// Linear order: x, y, z.
pub type Linear = [u64; 3];

impl Cubic {
    pub fn new(f: Field, c: [u64; 10]) -> Self {
        Self { f, c }
    }

    pub fn zero(f: Field) -> Self {
        Self::new(f, [0; 10])
    }

    pub fn add(&self, other: &Self) -> Self {
        let mut out = [0; 10];
        for i in 0..10 {
            out[i] = self.f.add(self.c[i], other.c[i]);
        }
        Self::new(self.f, out)
    }

    pub fn scale(&self, a: u64) -> Self {
        let mut out = [0; 10];
        for i in 0..10 {
            out[i] = self.f.mul(a, self.c[i]);
        }
        Self::new(self.f, out)
    }

    pub fn combine(&self, a: u64, other: &Self, b: u64) -> Self {
        self.scale(a).add(&other.scale(b))
    }

    pub fn eval(&self, p: [u64; 3]) -> u64 {
        let [x, y, z] = p;
        let f = self.f;
        let x2 = f.mul(x, x);
        let y2 = f.mul(y, y);
        let z2 = f.mul(z, z);
        let mon = [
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
        ];
        self.c
            .iter()
            .zip(mon)
            .fold(0, |acc, (&a, m)| f.add(acc, f.mul(a, m)))
    }

    pub fn partial(&self, var: usize) -> Quadratic {
        let f = self.f;
        let mut q = [0; 6];
        let mut put = |i: usize, a: u64| q[i] = f.add(q[i], a);
        match var {
            0 => {
                put(0, f.mul(3, self.c[0]));
                put(3, f.mul(2, self.c[3]));
                put(4, f.mul(2, self.c[4]));
                put(1, self.c[5]);
                put(2, self.c[7]);
                put(5, self.c[9]);
            }
            1 => {
                put(1, f.mul(3, self.c[1]));
                put(0, self.c[3]);
                put(3, f.mul(2, self.c[5]));
                put(5, f.mul(2, self.c[6]));
                put(2, self.c[8]);
                put(4, self.c[9]);
            }
            2 => {
                put(2, f.mul(3, self.c[2]));
                put(0, self.c[4]);
                put(1, self.c[6]);
                put(4, f.mul(2, self.c[7]));
                put(5, f.mul(2, self.c[8]));
                put(3, self.c[9]);
            }
            _ => panic!("invalid variable"),
        }
        q
    }
}

pub fn quadratic_partial(f: Field, q: &Quadratic, var: usize) -> Linear {
    let mut l = [0; 3];
    match var {
        0 => {
            l[0] = f.mul(2, q[0]);
            l[1] = q[3];
            l[2] = q[4];
        }
        1 => {
            l[1] = f.mul(2, q[1]);
            l[0] = q[3];
            l[2] = q[5];
        }
        2 => {
            l[2] = f.mul(2, q[2]);
            l[0] = q[4];
            l[1] = q[5];
        }
        _ => panic!("invalid variable"),
    }
    l
}

fn linear_mul(f: Field, a: &Linear, b: &Linear) -> Quadratic {
    let mut q = [0; 6];
    for i in 0..3 {
        for j in 0..3 {
            let index = match (i, j) {
                (0, 0) => 0,
                (1, 1) => 1,
                (2, 2) => 2,
                (0, 1) | (1, 0) => 3,
                (0, 2) | (2, 0) => 4,
                (1, 2) | (2, 1) => 5,
                _ => unreachable!(),
            };
            q[index] = f.add(q[index], f.mul(a[i], b[j]));
        }
    }
    q
}

fn quadratic_linear_mul(f: Field, q: &Quadratic, l: &Linear) -> Cubic {
    let mut c = [0; 10];
    // Quadratic monomial order and the variable multiplied by it.
    let qmon = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)];
    for (i, &(a, b)) in qmon.iter().enumerate() {
        for (var, &lv) in l.iter().enumerate() {
            let mut e = [0usize; 3];
            e[a] += 1;
            e[b] += 1;
            e[var] += 1;
            let index = cubic_index(e);
            c[index] = f.add(c[index], f.mul(q[i], lv));
        }
    }
    Cubic::new(f, c)
}

fn cubic_index(e: [usize; 3]) -> usize {
    match (e[0], e[1], e[2]) {
        (3, 0, 0) => 0,
        (0, 3, 0) => 1,
        (0, 0, 3) => 2,
        (2, 1, 0) => 3,
        (2, 0, 1) => 4,
        (1, 2, 0) => 5,
        (0, 2, 1) => 6,
        (1, 0, 2) => 7,
        (0, 1, 2) => 8,
        (1, 1, 1) => 9,
        _ => panic!("not a cubic monomial"),
    }
}

pub fn jacobian(f: Field, q: &[Quadratic; 3]) -> Cubic {
    let mut cols: [[Linear; 3]; 3] = [[[0; 3]; 3]; 3];
    for var in 0..3 {
        for row in 0..3 {
            cols[var][row] = quadratic_partial(f, &q[row], var);
        }
    }
    let mut out = Cubic::zero(f);
    for perm in [
        [0, 1, 2],
        [1, 2, 0],
        [2, 0, 1],
        [0, 2, 1],
        [2, 1, 0],
        [1, 0, 2],
    ] {
        let inversions = (perm[0] > perm[1]) as usize
            + (perm[0] > perm[2]) as usize
            + (perm[1] > perm[2]) as usize;
        let q = linear_mul(f, &cols[0][perm[0]], &cols[1][perm[1]]);
        let term = quadratic_linear_mul(f, &q, &cols[2][perm[2]]);
        out = if inversions % 2 == 0 {
            out.add(&term)
        } else {
            out.add(&term.scale(f.neg(1)))
        };
    }
    out
}

/// Sylvester's determinant formula for the resultant of three ternary
/// quadratics.  The determinant is divided by 512 = 2^9.
pub fn resultant_quadratics(f: Field, q: &[Quadratic; 3]) -> Result<u64, String> {
    let j = jacobian(f, q);
    let mut rows = Vec::with_capacity(6);
    rows.extend(q.iter().map(|x| x.to_vec()));
    for var in 0..3 {
        rows.push(j.partial(var).to_vec());
    }
    let det = determinant(f, &rows)?;
    f.div(det, 512)
}

/// The resultant of the three partial derivatives is the discriminant up to
/// the standard nonzero normalization.  Zero exactly detects a singular cubic.
pub fn cubic_discriminant(c: &Cubic) -> Result<u64, String> {
    resultant_quadratics(c.f, &[c.partial(0), c.partial(1), c.partial(2)])
}
