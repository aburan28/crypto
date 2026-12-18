// Vendored unchanged from isogeny-labs/crypto#8170 `research/prime_correlated_la_ap_followup_20261214/native/apctl/src/ec.rs` (with credit).

//! Short-Weierstrass curve y^2 = x^3 + a x + b over F_p (p < 2^31), affine group law with
//! operation counters (group additions, field multiplications, field inversions).
use std::cell::Cell;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Pt {
    Inf,
    Aff(u64, u64),
}

impl Pt {
    pub fn x(&self) -> Option<u64> {
        match self {
            Pt::Aff(x, _) => Some(*x),
            Pt::Inf => None,
        }
    }
}

pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    /// group order (prime, != p)
    pub r: u64,
    pub adds: Cell<u64>,
    pub muls: Cell<u64>,
    pub invs: Cell<u64>,
}

pub fn modpow(mut b: u64, mut e: u64, m: u64) -> u64 {
    let mut acc = 1u64 % m;
    b %= m;
    while e > 0 {
        if e & 1 == 1 {
            acc = acc * b % m;
        }
        b = b * b % m;
        e >>= 1;
    }
    acc
}

/// Modular inverse by the extended Euclidean algorithm; panics if not invertible.
pub fn modinv(a: u64, m: u64) -> u64 {
    let (mut t, mut nt) = (0i128, 1i128);
    let (mut r, mut nr) = (m as i128, (a % m) as i128);
    while nr != 0 {
        let q = r / nr;
        (t, nt) = (nt, t - q * nt);
        (r, nr) = (nr, r - q * nr);
    }
    assert_eq!(r, 1, "{} not invertible mod {}", a, m);
    if t < 0 {
        (t + m as i128) as u64
    } else {
        t as u64
    }
}

/// Deterministic primality test by trial division (inputs here are < 2^23).
pub fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    if n.is_multiple_of(2) {
        return n == 2;
    }
    let mut d = 3u64;
    while d * d <= n {
        if n.is_multiple_of(d) {
            return false;
        }
        d += 2;
    }
    true
}

/// Legendre symbol chi(a) in {-1, 0, 1} for odd prime p.
pub fn legendre(a: u64, p: u64) -> i64 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    if modpow(a, (p - 1) / 2, p) == 1 {
        1
    } else {
        -1
    }
}

/// Square root of `a` mod odd prime `p` (Tonelli-Shanks). Returns the smaller of the two roots.
pub fn sqrt_mod(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if legendre(a, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        let r = modpow(a, (p + 1) / 4, p);
        return Some(r.min(p - r));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q /= 2;
        s += 1;
    }
    let mut z = 2u64;
    while legendre(z, p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = modpow(z, q, p);
    let mut t = modpow(a, q, p);
    let mut r = modpow(a, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 0u32;
        let mut t2 = t;
        while t2 != 1 {
            t2 = t2 * t2 % p;
            i += 1;
            assert!(i < m, "tonelli-shanks failed");
        }
        let bexp = modpow(c, 1u64 << (m - i - 1), p);
        m = i;
        c = bexp * bexp % p;
        t = t * c % p;
        r = r * bexp % p;
    }
    Some(r.min(p - r))
}

impl Curve {
    pub fn new(p: u64, a: u64, b: u64, r: u64) -> Curve {
        Curve { p, a, b, r, adds: Cell::new(0), muls: Cell::new(0), invs: Cell::new(0) }
    }
    pub fn rhs(&self, x: u64) -> u64 {
        (x % self.p * x % self.p * x % self.p + self.a * x % self.p + self.b) % self.p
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
            Pt::Aff(x, y) => {
                if y == 0 {
                    Pt::Aff(x, 0)
                } else {
                    Pt::Aff(x, self.p - y)
                }
            }
        }
    }
    /// Affine addition: 1 inversion, 2 or 3 multiplications. Counted.
    pub fn add(&self, p1: Pt, p2: Pt) -> Pt {
        self.adds.set(self.adds.get() + 1);
        let (x1, y1, x2, y2) = match (p1, p2) {
            (Pt::Inf, q) => return q,
            (q, Pt::Inf) => return q,
            (Pt::Aff(x1, y1), Pt::Aff(x2, y2)) => (x1, y1, x2, y2),
        };
        let p = self.p;
        if x1 == x2 && (y1 + y2) % p == 0 {
            return Pt::Inf;
        }
        let lam = if x1 == x2 && y1 == y2 {
            // (3 x^2 + a) / (2 y): 2 muls + 1 inv
            self.muls.set(self.muls.get() + 2);
            self.invs.set(self.invs.get() + 1);
            let num = (3 * (x1 * x1 % p) % p + self.a) % p;
            num * modinv(2 * y1 % p, p) % p
        } else {
            // (y2 - y1) / (x2 - x1): 1 mul + 1 inv
            self.muls.set(self.muls.get() + 1);
            self.invs.set(self.invs.get() + 1);
            let num = (y2 + p - y1) % p;
            let den = (x2 + p - x1) % p;
            num * modinv(den, p) % p
        };
        self.muls.set(self.muls.get() + 2);
        let x3 = (lam * lam % p + 2 * p - x1 - x2) % p;
        let y3 = (lam * ((x1 + p - x3) % p) % p + p - y1) % p;
        Pt::Aff(x3, y3)
    }
    /// Double-and-add scalar multiplication.
    pub fn mul(&self, mut k: u64, base: Pt) -> Pt {
        let mut acc = Pt::Inf;
        let mut cur = base;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, cur);
            }
            cur = self.add(cur, cur);
            k >>= 1;
        }
        acc
    }
    pub fn on_curve(&self, q: Pt) -> bool {
        match q {
            Pt::Inf => true,
            Pt::Aff(x, y) => y * y % self.p == self.rhs(x),
        }
    }
}

/// Table of quadratic characters mod p: 2 for 0, 1 for a nonzero square, 0 for a non-residue.
pub fn qr_table(p: u64) -> Vec<u8> {
    let mut t = vec![0u8; p as usize];
    t[0] = 2;
    let mut y = 1u64;
    while y <= p / 2 {
        t[(y * y % p) as usize] = 1;
        y += 1;
    }
    t
}

/// #E(F_p) for y^2 = x^3 + a x + b, by summing the quadratic character of the right-hand side.
pub fn curve_order(p: u64, a: u64, b: u64, qr: &[u8]) -> u64 {
    let mut n = p + 1;
    let mut acc = 0i64;
    for x in 0..p {
        let v = (x % p * x % p * x % p + a * x % p + b) % p;
        acc += match qr[v as usize] {
            2 => 0,
            1 => 1,
            _ => -1,
        };
    }
    n = (n as i64 + acc) as u64;
    n
}

/// Frozen instance rule: a = 3, smallest b >= 1 with prime group order != p.
pub fn find_curve(p: u64) -> (u64, u64) {
    let qr = qr_table(p);
    for b in 1..p {
        if (4 * (3u64 * 3 % p) % p * 3 % p + 27 * (b * b % p)).is_multiple_of(p) {
            continue; // singular
        }
        let n = curve_order(p, 3, b, &qr);
        if n != p && is_prime(n) {
            return (b, n);
        }
    }
    panic!("no prime-order curve for p={}", p);
}

/// Frozen generator rule: smallest x >= 1 with a nonzero smaller-y root.
pub fn generator(c: &Curve) -> Pt {
    for x in 1..c.p {
        if let Some(y) = sqrt_mod(c.rhs(x), c.p) {
            if y != 0 {
                return Pt::Aff(x, y);
            }
        }
    }
    panic!("no generator for p={}", c.p);
}

/// Convenience constructor used by the binary.
pub fn ec_curve(p: u64, b: u64, r: u64) -> Curve {
    Curve::new(p, 3, b, r)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sqrt_round_trip() {
        for &p in &[16381u64, 65537, 262147, 1048573] {
            for v in 1..200u64 {
                if let Some(r) = sqrt_mod(v, p) {
                    assert_eq!(r * r % p, v % p, "p={} v={}", p, v);
                    assert!(r <= p - r);
                }
            }
        }
    }

    #[test]
    fn group_law_matches_scalar_multiples() {
        let (b, n) = find_curve(16381);
        assert_eq!((b, n), (12, 16493), "frozen instance for p=16381");
        let c = Curve::new(16381, 3, b, n);
        let g = generator(&c);
        assert!(c.on_curve(g));
        assert_eq!(c.mul(n, g), Pt::Inf, "G has order dividing n");
        let mut acc = Pt::Inf;
        for k in 1..300u64 {
            acc = c.add(acc, g);
            assert_eq!(acc, c.mul(k, g), "k={}", k);
            assert!(c.on_curve(acc));
        }
        assert_eq!(c.add(g, c.neg(g)), Pt::Inf);
    }

    #[test]
    fn predecessor_instances_reproduce() {
        // Independent recomputation of the four curves frozen by isogeny-labs/crypto#8148.
        for &(p, b, n, gx, gy) in &[
            (16381u64, 12u64, 16493u64, 1u64, 4u64),
            (65537, 73, 65983, 1, 8894),
            (262147, 16, 262027, 5, 50820),
            (1048573, 20, 1046993, 5, 231632),
        ] {
            assert_eq!(find_curve(p), (b, n), "curve for p={}", p);
            let c = Curve::new(p, 3, b, n);
            assert_eq!(generator(&c), Pt::Aff(gx, gy), "generator for p={}", p);
        }
    }

    #[test]
    fn counters_count() {
        let c = Curve::new(16381, 3, 12, 16493);
        let g = generator(&c);
        c.reset_counters();
        let _ = c.add(g, g);
        let (a, m, i) = c.counters();
        assert_eq!((a, m, i), (1, 4, 1));
    }
}
