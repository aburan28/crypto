//! Counted short-Weierstrass arithmetic on the native `FastCurve`
//! (`prime_fast`). Group operations are counted at call level; the field
//! cost of each affine operation is charged with the exact primitive counts
//! of the native `add_with_inv`/`double` bodies (addition: 1 inv, 1 sq, 2
//! mul, 5 add/sub; doubling: 1 inv, 2 sq, 2 mul, 7 add/sub).

use crypto_lib::cryptanalysis::prime_fast::{FastCurve, Pt};

use crate::fixtures::Fixture;
use crate::ledger;

#[derive(Clone, Debug)]
pub struct C {
    pub fc: FastCurve,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub r: u64,
    pub fp: crypto_lib::cryptanalysis::prime_fast::Fp64,
}

pub type P = Pt;

impl C {
    pub fn new(f: &Fixture) -> Self {
        let fc = FastCurve::new(f.id, f.p, f.a, f.b, f.r);
        let fp = fc.f;
        C {
            fc,
            p: f.p,
            a: f.a,
            b: f.b,
            r: f.r,
            fp,
        }
    }
    pub fn pt(&self, x: u64, y: u64) -> P {
        self.fc.point(x, y)
    }
    pub fn xy(&self, pt: P) -> (u64, u64) {
        self.fc.canonical(pt)
    }
    pub fn on_curve(&self, x: u64, y: u64) -> bool {
        self.fc.is_on_curve(self.pt(x, y))
    }
    pub fn neg(&self, pt: P) -> P {
        self.fc.neg(pt)
    }
    pub fn add(&self, x: Option<P>, y: Option<P>) -> Option<P> {
        let doubling = matches!((x, y), (Some(a), Some(b)) if a.x == b.x && a.y == b.y);
        if matches!((x, y), (None, _) | (_, None)) {
            return self.fc.add(x, y);
        }
        ledger::bump(|o| {
            if doubling {
                o.g_double += 1;
                o.f_inv += 1;
                o.f_sq += 2;
                o.f_mul += 2;
                o.f_add += 7;
            } else {
                o.g_add += 1;
                o.f_inv += 1;
                o.f_sq += 1;
                o.f_mul += 2;
                o.f_add += 5;
            }
        });
        self.fc.add(x, y)
    }
    /// Signed addition `sgn * x + y` (`sgn ∈ {1,-1}`), one counted group op.
    pub fn add_signed(&self, sgn: i8, x: P, y: Option<P>) -> Option<P> {
        let x = if sgn == 1 { x } else { self.neg(x) };
        self.add(Some(x), y)
    }
    pub fn mul(&self, x: Option<P>, k: u64) -> Option<P> {
        ledger::bump(|o| o.g_mul += 1);
        self.fc.mul(x, k)
    }
    pub fn combine(&self, g: P, q: P, u: u64, v: u64) -> Option<P> {
        ledger::bump(|o| o.g_combine += 1);
        self.fc.combine(g, q, u, v)
    }
    /// Native inverse in `F_r`.
    pub fn inv_r(&self, x: u64) -> u64 {
        crypto_lib::cryptanalysis::prime_fast::inv_mod_u64(x, self.r)
    }
    pub fn lift_x(&self, x: u64) -> Option<P> {
        ledger::bump(|o| o.other += 1);
        self.fc.lift_x(x)
    }
}

/// Counted field arithmetic on canonical residues over native `Fp64::reduce`.
#[derive(Clone, Copy, Debug)]
pub struct F {
    pub p: u64,
    pub fp: crypto_lib::cryptanalysis::prime_fast::Fp64,
}

impl F {
    pub fn new(p: u64) -> Self {
        F {
            p,
            fp: crypto_lib::cryptanalysis::prime_fast::Fp64::new(p),
        }
    }
    pub fn add(&self, a: u64, b: u64) -> u64 {
        ledger::bump(|o| o.f_add += 1);
        let s = a + b;
        if s >= self.p {
            s - self.p
        } else {
            s
        }
    }
    pub fn sub(&self, a: u64, b: u64) -> u64 {
        ledger::bump(|o| o.f_add += 1);
        let d = a as i128 - b as i128;
        if d < 0 {
            (d + self.p as i128) as u64
        } else {
            d as u64
        }
    }
    pub fn mul(&self, a: u64, b: u64) -> u64 {
        ledger::bump(|o| o.f_mul += 1);
        // native Montgomery reduction: (a · bR) R^-1 = a b mod p
        self.fp.reduce(a as u128 * self.fp.to_mont(b) as u128)
    }
    pub fn sq(&self, a: u64) -> u64 {
        self.mul(a, a)
    }
    pub fn neg(&self, a: u64) -> u64 {
        if a == 0 {
            0
        } else {
            self.p - a
        }
    }
    /// Native inverse (`Fp64::inv`), charged as one inversion.
    pub fn inv(&self, a: u64) -> u64 {
        ledger::bump(|o| o.f_inv += 1);
        self.fp.from_mont(self.fp.inv(self.fp.to_mont(a)))
    }
    pub fn pow(&self, a: u64, e: u64) -> u64 {
        self.fp.from_mont(self.fp.pow(self.fp.to_mont(a), e))
    }
    /// Native Tonelli–Shanks / exponent square root; `None` for a non-residue.
    pub fn sqrt(&self, a: u64) -> Option<u64> {
        ledger::bump(|o| o.other += 1);
        let r = self.fp.sqrt(self.fp.to_mont(a))?;
        Some(self.fp.from_mont(r))
    }
    /// Legendre symbol as `1` (residue, nonzero), `0`, or `-1`.
    pub fn legendre(&self, a: u64) -> i32 {
        if a == 0 {
            return 0;
        }
        if self.pow(a, (self.p - 1) / 2) == 1 {
            1
        } else {
            -1
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fixtures;

    #[test]
    fn counted_arithmetic_agrees_with_native_jacobian_multiples() {
        let f = fixtures::get("T1009");
        let c = C::new(&f);
        let g = c.pt(f.gx, f.gy);
        for k in [1u64, 2, 3, 5, 17, 1012] {
            let native = c.mul(Some(g), k).unwrap();
            let mut acc: Option<P> = None;
            for _ in 0..k {
                acc = c.add(acc, Some(g));
            }
            assert_eq!(c.xy(acc.unwrap()), c.xy(native));
        }
    }

    #[test]
    fn field_helpers() {
        let f = F::new(1009);
        assert_eq!(f.mul(1000, 1000), 1000u64 * 1000 % 1009);
        assert_eq!(f.mul(f.inv(7), 7), 1);
        assert_eq!(f.legendre(4), 1);
        assert_eq!(f.sqrt(4).map(|s| s * s % 1009), Some(4));
    }
}
