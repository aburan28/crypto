//! Small prime-field helpers (u64, p < 2^32).

pub fn modpow(mut b: u64, mut e: u64, m: u64) -> u64 {
    let mut r = 1u64;
    b %= m;
    while e > 0 {
        if e & 1 == 1 {
            r = (u128::from(r) * u128::from(b) % u128::from(m)) as u64;
        }
        b = (u128::from(b) * u128::from(b) % u128::from(m)) as u64;
        e >>= 1;
    }
    r
}

/// Tonelli-Shanks (p = 3 mod 4 shortcut). Returns the root as produced, which SEEDS.json freezes.
pub fn sqrt_mod(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if modpow(a, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(modpow(a, (p + 1) / 4, p));
    }
    let (mut q, mut s) = (p - 1, 0u32);
    while q % 2 == 0 {
        q /= 2;
        s += 1;
    }
    let mut z = 2u64;
    while modpow(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let (mut m, mut c, mut t, mut r) = (s, modpow(z, q, p), modpow(a, q, p), modpow(a, q.div_ceil(2), p));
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
    Some(r)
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

/// `#E(F_p)` for y^2 = x^3 + a x + b by direct Legendre count.
pub fn count_points(p: u64, a: u64, b: u64) -> u64 {
    let mut cnt = 1u64;
    for x in 0..p {
        let rhs = (x * x % p * x % p + a * x + b) % p;
        if rhs == 0 {
            cnt += 1;
        } else if modpow(rhs, (p - 1) / 2, p) == 1 {
            cnt += 2;
        }
    }
    cnt
}

/// a = 3 fixed; smallest b >= 1 with prime order != p. Returns (b, N).
pub fn find_curve(p: u64) -> (u64, u64) {
    for b in 1..10_000u64 {
        let n = count_points(p, 3, b);
        if n != p && is_prime(n) {
            return (b, n);
        }
    }
    panic!("no prime-order curve found for p={p}");
}

/// First x >= 1 with rhs a nonzero QR; y as returned by sqrt_mod.
pub fn generator(p: u64, a: u64, b: u64) -> (u64, u64) {
    for x in 1..p {
        let rhs = (x * x % p * x % p + a * x + b) % p;
        if let Some(y) = sqrt_mod(rhs, p) {
            if y != 0 {
                return (x, y);
            }
        }
    }
    panic!("no generator");
}
