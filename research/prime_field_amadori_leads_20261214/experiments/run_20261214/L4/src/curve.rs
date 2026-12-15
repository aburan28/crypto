use crate::field::*;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Pt {
    O,
    A(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct Curve {
    pub f: F,
    pub a: u64,
    pub b: u64,
}

impl Curve {
    pub fn new(p: u64, a: i64, b: i64) -> Curve {
        let f = F { p };
        Curve { f, a: f.from_i64(a), b: f.from_i64(b) }
    }

    /// Uncounted x^3 + a x + b.
    pub fn rhs(&self, x: u64) -> u64 {
        let f = self.f;
        let x2 = f.mulr(x, x);
        let x3 = f.mulr(x2, x);
        (x3 + f.mulr(self.a, x) + self.b) % f.p
    }

    pub fn on_curve(&self, pt: Pt) -> bool {
        match pt {
            Pt::O => true,
            Pt::A(x, y) => x < self.f.p && y < self.f.p && self.f.mulr(y, y) == self.rhs(x),
        }
    }

    pub fn neg(&self, pt: Pt) -> Pt {
        bump(NEG);
        match pt {
            Pt::O => Pt::O,
            Pt::A(x, y) => Pt::A(x, if y == 0 { 0 } else { self.f.p - y }),
        }
    }

    /// Affine addition with all field operations counted.
    pub fn add(&self, p1: Pt, p2: Pt) -> Pt {
        let f = &self.f;
        match (p1, p2) {
            (Pt::O, q) => q,
            (q, Pt::O) => q,
            (Pt::A(x1, y1), Pt::A(x2, y2)) => {
                if x1 == x2 {
                    if f.add(y1, y2) == 0 {
                        bump(GADD);
                        return Pt::O;
                    }
                    bump(GDBL);
                    let num = f.add(f.mul(3, f.sq(x1)), self.a);
                    let den = f.add(y1, y1);
                    let l = f.mul(num, f.inv(den));
                    let x3 = f.sub(f.sq(l), f.add(x1, x1));
                    let y3 = f.sub(f.mul(l, f.sub(x1, x3)), y1);
                    Pt::A(x3, y3)
                } else {
                    bump(GADD);
                    let l = f.mul(f.sub(y2, y1), f.inv(f.sub(x2, x1)));
                    let x3 = f.sub(f.sub(f.sq(l), x1), x2);
                    let y3 = f.sub(f.mul(l, f.sub(x1, x3)), y1);
                    Pt::A(x3, y3)
                }
            }
        }
    }

    pub fn mul(&self, mut k: u64, p: Pt) -> Pt {
        let mut r = Pt::O;
        let mut base = p;
        while k > 0 {
            if k & 1 == 1 {
                r = self.add(r, base);
            }
            k >>= 1;
            if k > 0 {
                base = self.add(base, base);
            }
        }
        r
    }

    /// Uncounted full point count by Legendre symbols (validation only).
    pub fn count_points(&self) -> u64 {
        let mut n = 1u64;
        for x in 0..self.f.p {
            let r = self.rhs(x);
            if r == 0 {
                n += 1;
            } else if self.f.legendre_raw(r) == 1 {
                n += 2;
            }
        }
        n
    }

    /// Uncounted list of all affine points (small p only).
    pub fn all_points(&self) -> Vec<Pt> {
        let f = self.f;
        let nu = f.nonresidue();
        let mut v = Vec::new();
        for x in 0..f.p {
            let r = self.rhs(x);
            if r == 0 {
                v.push(Pt::A(x, 0));
            } else if f.legendre_raw(r) == 1 {
                let y = f.sqrt(r, nu).unwrap();
                v.push(Pt::A(x, y));
                v.push(Pt::A(x, f.p - y));
            }
        }
        v
    }
}
