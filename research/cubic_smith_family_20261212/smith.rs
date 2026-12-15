use crate::{carrier::*, field::*};

#[derive(Clone, Copy, Debug)]
pub struct Map {
    pub n: [K; 3],
    pub d: [K; 3],
    pub pole: i64,
}
fn eval(c: [K; 3], s: K) -> K {
    (c[2] * s + c[1]) * s + c[0]
}
impl Map {
    pub fn num(self, s: K) -> K {
        s.cube() + eval(self.n, s)
    }
    pub fn den(self, s: K) -> K {
        eval(self.d, s)
    }
    pub fn derivative(self, s: K, t: K) -> K {
        f(3) * s.sq() + f(2) * (self.n[2] - t * self.d[2]) * s + self.n[1] - t * self.d[1]
    }
    pub fn value(self, s: K) -> K {
        self.num(s) * self.den(s).inv()
    }
    // Discriminant of the monic cubic in the fibre over t.
    fn disc(self, t: K) -> K {
        let [c, b, a]: [K; 3] = std::array::from_fn(|i| self.n[i] - t * self.d[i]);
        a.sq() * b.sq() - f(4) * b.cube() - f(4) * a.cube() * c - f(27) * c.sq() + f(18) * a * b * c
    }
    pub fn regular(self, h: Source) -> bool {
        if self.pole == P || self.pole == h.c.base() || self.disc(self.value(U)) == Z {
            return false;
        }
        // A collision of critical values for a separable cubic is total
        // ramification. Test squarefreeness over the algebraic closure.
        let mut a: Vec<_> = (0..5).map(|i| self.disc(f(i))).collect();
        // Expand in the Newton forward-difference basis.
        let mut poly = [Z; 5];
        let mut basis = [O, Z, Z, Z, Z];
        for i in 0..5 {
            for j in 0..5 {
                poly[j] = poly[j] + a[0] * basis[j]
            }
            for j in 0..4 - i {
                a[j] = a[j + 1] - a[j]
            }
            for j in (0..5).rev() {
                basis[j] = (if j == 0 { Z } else { basis[j - 1] } - f(i as i64) * basis[j])
                    * f(i as i64 + 1).inv()
            }
        }
        assert_ne!(poly[4], Z);
        for t in (5..P).map(f) {
            assert_eq!(self.disc(t), poly.iter().rev().fold(Z, |s, &c| s * t + c));
        }
        let mut a = poly.to_vec();
        let mut b: Vec<_> = (1..5).map(|i| f(i) * poly[i as usize]).collect();
        loop {
            while b.last() == Some(&Z) {
                b.pop();
            }
            if b.is_empty() {
                return a.len() == 1;
            }
            while a.len() >= b.len() {
                let offset = a.len() - b.len();
                let k = *a.last().unwrap() * b.last().unwrap().inv();
                for j in 0..b.len() {
                    a[offset + j] = a[offset + j] - k * b[j]
                }
                assert_eq!(a.pop(), Some(Z));
            }
            std::mem::swap(&mut a, &mut b);
        }
    }
    pub fn alpha(self, h: Source, k: usize) -> K {
        let mut lead = -f(64) * self.num(h.c);
        for (i, x) in roots().into_iter().enumerate() {
            let y = h.beta[(i + k) % 3];
            assert_eq!(self.value(x), self.value(y));
            lead = lead * self.den(x) * self.den(y);
        }
        assert_ne!(lead.base(), 0);
        lead
    }
}

// One representative modulo Mobius transformations of the target.
// Code 31 denotes an additional pole at infinity.
pub fn maps(h: Source, k: usize) -> Vec<Map> {
    let mut out = Vec::new();
    let (a, b) = (U, h.beta[k]);
    for pole in 0..=P {
        let r = f(pole);
        let d = if pole == P {
            [-h.c, O, Z]
        } else {
            [h.c * r, -h.c - r, O]
        };
        let (da, db) = (eval(d, a), eval(d, b));
        let j = if pole == P { 2 } else { 1 };
        let m = a.pow(j) * db - b.pow(j) * da;
        let l = db - da;
        let w = a.cube() * db - b.cube() * da;
        for x in (0..P).map(f) {
            let v = w + x * m;
            for y in (0..P).map(f) {
                if v + y * l != Z {
                    continue;
                }
                let mut g = Map {
                    n: [y, Z, Z],
                    d,
                    pole,
                };
                g.n[j as usize] = x;
                if g.num(h.c) != Z && (pole == P || g.num(r) != Z) {
                    out.push(g)
                }
            }
        }
    }
    out
}
