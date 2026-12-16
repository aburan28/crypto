//! Short-Weierstrass curve over F_p (p < 2^31) with operation counters.
use std::cell::Cell;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Pt {
    Inf,
    Aff(u64, u64),
}

pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub r: u64,
    pub adds: Cell<u64>,
    pub muls: Cell<u64>,
    pub invs: Cell<u64>,
}

pub fn modpow(mut b: u64, mut e: u64, m: u64) -> u64 {
    let mut r = 1u64 % m;
    b %= m;
    while e > 0 {
        if e & 1 == 1 {
            r = r * b % m;
        }
        b = b * b % m;
        e >>= 1;
    }
    r
}

/// Modular inverse by extended Euclid (m prime or gcd(a,m)=1).
pub fn modinv(a: u64, m: u64) -> u64 {
    let (mut t, mut nt) = (0i64, 1i64);
    let (mut r, mut nr) = (m as i64, (a % m) as i64);
    while nr != 0 {
        let q = r / nr;
        (t, nt) = (nt, t - q * nt);
        (r, nr) = (nr, r - q * nr);
    }
    assert_eq!(r, 1, "not invertible");
    if t < 0 { (t + m as i64) as u64 } else { t as u64 }
}

pub fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    let mut d = 2u64;
    while d * d <= n {
        if n.is_multiple_of(d) {
            return false;
        }
        d += 1;
    }
    true
}

/// Square root mod prime p (Tonelli-Shanks); returns the smaller root.
pub fn sqrt_mod(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if modpow(a, (p - 1) / 2, p) != 1 {
        return None;
    }
    let r = if p % 4 == 3 {
        modpow(a, (p + 1) / 4, p)
    } else {
        let (mut q, mut s) = (p - 1, 0u32);
        while q % 2 == 0 {
            q /= 2;
            s += 1;
        }
        let mut z = 2u64;
        while modpow(z, (p - 1) / 2, p) != p - 1 {
            z += 1;
        }
        let (mut m, mut c, mut t, mut r) = (s, modpow(z, q, p), modpow(a, q, p), modpow(a, (q + 1).div_ceil(2), p));
        while t != 1 {
            let mut i = 1u32;
            let mut tmp = t * t % p;
            while tmp != 1 {
                tmp = tmp * tmp % p;
                i += 1;
            }
            let b = modpow(c, 1u64 << (m - i - 1), p);
            m = i;
            c = b * b % p;
            t = t * c % p;
            r = r * b % p;
        }
        r
    };
    Some(r.min(p - r))
}

impl Curve {
    pub fn new(p: u64, a: u64, b: u64, r: u64) -> Curve {
        Curve { p, a, b, r, adds: Cell::new(0), muls: Cell::new(0), invs: Cell::new(0) }
    }
    pub fn rhs(&self, x: u64) -> u64 {
        let p = self.p;
        (x * x % p * x % p + self.a * x % p + self.b) % p
    }
    pub fn reset_counters(&self) {
        self.adds.set(0);
        self.muls.set(0);
        self.invs.set(0);
    }
    pub fn counters(&self) -> (u64, u64, u64) {
        (self.adds.get(), self.muls.get(), self.invs.get())
    }
    pub fn neg(&self, q: Pt) -> Pt {
        match q {
            Pt::Inf => Pt::Inf,
            Pt::Aff(x, y) => Pt::Aff(x, (self.p - y) % self.p),
        }
    }
    pub fn add(&self, p1: Pt, p2: Pt) -> Pt {
        let p = self.p;
        match (p1, p2) {
            (Pt::Inf, q) | (q, Pt::Inf) => q,
            (Pt::Aff(x1, y1), Pt::Aff(x2, y2)) => {
                self.adds.set(self.adds.get() + 1);
                let lam;
                if x1 == x2 {
                    if (y1 + y2) % p == 0 {
                        return Pt::Inf;
                    }
                    let num = (3 * (x1 * x1 % p) + self.a) % p;
                    lam = num * modinv(2 * y1 % p, p) % p;
                    self.muls.set(self.muls.get() + 4);
                } else {
                    lam = (y2 + p - y1) % p * modinv((x2 + p - x1) % p, p) % p;
                    self.muls.set(self.muls.get() + 3);
                }
                self.invs.set(self.invs.get() + 1);
                let x3 = (lam * lam % p + 2 * p - x1 - x2) % p;
                let y3 = (lam * ((x1 + p - x3) % p) % p + p - y1) % p;
                Pt::Aff(x3, y3)
            }
        }
    }
    pub fn mul(&self, mut k: u64, mut base: Pt) -> Pt {
        let mut acc = Pt::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }
}

/// Smallest b >= 1 with y^2 = x^3 + 3x + b of prime order != p. Returns (b, order).
pub fn find_curve(p: u64) -> (u64, u64) {
    let a = 3u64;
    for b in 1..2000u64 {
        if (4 * a * a * a + 27 * b % p * b).is_multiple_of(p) {
            continue;
        }
        let c = Curve::new(p, a, b, 0);
        let mut cnt = 1u64;
        for x in 0..p {
            let rhs = c.rhs(x);
            if rhs == 0 {
                cnt += 1;
            } else if modpow(rhs, (p - 1) / 2, p) == 1 {
                cnt += 2;
            }
        }
        if cnt != p && is_prime(cnt) {
            return (b, cnt);
        }
    }
    panic!("no prime-order curve for p={}", p);
}

/// Canonical generator: smallest x >= 1 whose smaller-y root is nonzero.
pub fn generator(c: &Curve) -> Pt {
    for x in 1..c.p {
        if let Some(y) = sqrt_mod(c.rhs(x), c.p) {
            if y != 0 {
                return Pt::Aff(x, y);
            }
        }
    }
    panic!("no point");
}

pub fn on_curve(c: &Curve, q: Pt) -> bool {
    match q {
        Pt::Inf => true,
        Pt::Aff(x, y) => y * y % c.p == c.rhs(x),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn group_law_small() {
        let p = 16381;
        let (b, n) = find_curve(p);
        let c = Curve::new(p, 3, b, n);
        let g = generator(&c);
        assert!(on_curve(&c, g));
        assert_eq!(c.mul(n, g), Pt::Inf);
        let h = c.mul(12345, g);
        assert!(on_curve(&c, h));
        assert_eq!(c.add(c.mul(7, g), c.mul(11, g)), c.mul(18, g));
        assert_eq!(c.add(h, c.neg(h)), Pt::Inf);
    }
    #[test]
    fn inv_and_sqrt() {
        assert_eq!(modinv(3, 7) * 3 % 7, 1);
        for p in [16381u64, 65537, 262147] {
            for a in 1..200u64 {
                if let Some(s) = sqrt_mod(a * a % p, p) {
                    assert!(s == a.min(p - a));
                }
            }
        }
    }
}
