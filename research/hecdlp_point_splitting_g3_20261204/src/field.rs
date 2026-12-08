//! Counted prime-field (`F_p`) and subgroup-scalar (`Z/rZ`) arithmetic,
//! deterministic SplitMix64 PRNG, Legendre/sqrt tables, and Montgomery batch inversion.

use std::ops::{Add, AddAssign};

/// Exact field-operation counters with canonical weighted cost
/// `FPM = fmul + fsqr + 10 * finv`.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct OpCount {
    pub fmul: u64,
    pub fsqr: u64,
    pub fadd: u64,
    pub finv: u64,
}

impl OpCount {
    pub const ZERO: Self = Self {
        fmul: 0,
        fsqr: 0,
        fadd: 0,
        finv: 0,
    };

    #[inline]
    pub fn fpm(&self) -> u64 {
        self.fmul + self.fsqr + 10 * self.finv
    }

    /// Sensitivity pricing with `fadd` weighted at `add_weight` (e.g. 0.0, 0.1, 1.0).
    #[inline]
    pub fn priced(&self, add_weight: f64) -> f64 {
        (self.fpm() as f64) + add_weight * (self.fadd as f64)
    }
}

impl Add for OpCount {
    type Output = Self;
    #[inline]
    fn add(self, rhs: Self) -> Self {
        Self {
            fmul: self.fmul + rhs.fmul,
            fsqr: self.fsqr + rhs.fsqr,
            fadd: self.fadd + rhs.fadd,
            finv: self.finv + rhs.finv,
        }
    }
}

impl AddAssign for OpCount {
    #[inline]
    fn add_assign(&mut self, rhs: Self) {
        self.fmul += rhs.fmul;
        self.fsqr += rhs.fsqr;
        self.fadd += rhs.fadd;
        self.finv += rhs.finv;
    }
}

/// Deterministic SplitMix64 PRNG (zero external dependencies, bitwise portable).
#[derive(Clone, Copy, Debug)]
pub struct Rng64 {
    state: u64,
}

impl Rng64 {
    #[inline]
    pub fn new(seed: u64) -> Self {
        Self {
            state: seed ^ 0x9E37_79B9_7F4A_7C15,
        }
    }

    #[inline]
    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        mix64(self.state)
    }

    #[inline]
    pub fn gen_range_u64(&mut self, upper: u64) -> u64 {
        assert!(upper > 0);
        self.next_u64() % upper
    }

    #[inline]
    pub fn gen_range_u128(&mut self, upper: u128) -> u128 {
        assert!(upper > 0);
        let hi = self.next_u64() as u128;
        let lo = self.next_u64() as u128;
        ((hi << 64) | lo) % upper
    }

    #[inline]
    pub fn gen_nonzero_u128(&mut self, r: u128) -> u128 {
        assert!(r > 1);
        1 + self.gen_range_u128(r - 1)
    }
}

#[inline]
pub fn mix64(mut z: u64) -> u64 {
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

/// Counted arithmetic over `F_p` for odd prime `p < 2^31`.
#[derive(Clone, Copy, Debug)]
pub struct Fp {
    pub p: u64,
}

impl Fp {
    #[inline]
    pub fn new(p: u64) -> Self {
        debug_assert!((3..(1u64 << 31)).contains(&p));
        Self { p }
    }

    #[inline]
    pub fn add(&self, a: u64, b: u64, ops: &mut OpCount) -> u64 {
        ops.fadd += 1;
        let s = a + b;
        if s >= self.p {
            s - self.p
        } else {
            s
        }
    }

    #[inline]
    pub fn sub(&self, a: u64, b: u64, ops: &mut OpCount) -> u64 {
        ops.fadd += 1;
        if a >= b {
            a - b
        } else {
            a + self.p - b
        }
    }

    #[inline]
    pub fn neg(&self, a: u64, ops: &mut OpCount) -> u64 {
        if a == 0 {
            0
        } else {
            ops.fadd += 1;
            self.p - a
        }
    }

    #[inline]
    pub fn dbl(&self, a: u64, ops: &mut OpCount) -> u64 {
        self.add(a, a, ops)
    }

    #[inline]
    pub fn mul(&self, a: u64, b: u64, ops: &mut OpCount) -> u64 {
        ops.fmul += 1;
        (a * b) % self.p
    }

    #[inline]
    pub fn sqr(&self, a: u64, ops: &mut OpCount) -> u64 {
        ops.fsqr += 1;
        (a * a) % self.p
    }

    #[inline]
    pub fn pow(&self, mut base: u64, mut exp: u64, ops: &mut OpCount) -> u64 {
        let mut acc = 1u64;
        base %= self.p;
        while exp > 0 {
            if exp & 1 == 1 {
                acc = self.mul(acc, base, ops);
            }
            exp >>= 1;
            if exp > 0 {
                base = self.sqr(base, ops);
            }
        }
        acc
    }

    #[inline]
    pub fn inv(&self, a: u64, ops: &mut OpCount) -> u64 {
        debug_assert!(a != 0 && a < self.p);
        ops.finv += 1;
        inv_mod_u64_raw(a, self.p)
    }

    /// Montgomery simultaneous inversion of `vals` (all must be nonzero mod `p`).
    /// Costs `1 finv + 3 * (k - 1) fmul` for `k >= 1`.
    pub fn batch_inv(&self, vals: &[u64], out: &mut [u64], ops: &mut OpCount) {
        let k = vals.len();
        assert_eq!(k, out.len());
        if k == 0 {
            return;
        }
        if k == 1 {
            out[0] = self.inv(vals[0], ops);
            return;
        }
        let mut prefix = vec![0u64; k];
        prefix[0] = vals[0];
        for i in 1..k {
            prefix[i] = self.mul(prefix[i - 1], vals[i], ops);
        }
        let mut inv_acc = self.inv(prefix[k - 1], ops);
        for i in (1..k).rev() {
            out[i] = self.mul(inv_acc, prefix[i - 1], ops);
            inv_acc = self.mul(inv_acc, vals[i], ops);
        }
        out[0] = inv_acc;
    }
}

/// Uncounted extended-GCD modular inverse for `0 < a < m`.
#[inline]
pub fn inv_mod_u64_raw(a: u64, m: u64) -> u64 {
    debug_assert!(a > 0 && m > 1);
    let (mut r0, mut r1) = (m as i128, (a % m) as i128);
    let (mut t0, mut t1) = (0i128, 1i128);
    while r1 != 0 {
        let q = r0 / r1;
        (r0, r1) = (r1, r0 - q * r1);
        (t0, t1) = (t1, t0 - q * t1);
    }
    debug_assert_eq!(r0, 1, "operand not invertible mod m");
    t0.rem_euclid(m as i128) as u64
}

#[inline]
pub fn pow_mod_u64_raw(mut base: u64, mut exp: u64, m: u64) -> u64 {
    let mut res = 1u64 % m;
    base %= m;
    while exp > 0 {
        if exp & 1 == 1 {
            res = ((res as u128 * base as u128) % m as u128) as u64;
        }
        base = ((base as u128 * base as u128) % m as u128) as u64;
        exp >>= 1;
    }
    res
}

/// Uncounted Tonelli-Shanks square root modulo odd prime `p`.
pub fn sqrt_mod_raw(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if pow_mod_u64_raw(a, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        let r = pow_mod_u64_raw(a, (p + 1) / 4, p);
        return Some(r.min(p - r));
    }
    let (mut q, mut s) = (p - 1, 0u32);
    while q.is_multiple_of(2) {
        q /= 2;
        s += 1;
    }
    let mut z = 2u64;
    while pow_mod_u64_raw(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = pow_mod_u64_raw(z, q, p);
    let mut t = pow_mod_u64_raw(a, q, p);
    let mut r = pow_mod_u64_raw(a, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 0u32;
        let mut tt = t;
        while tt != 1 {
            tt = (tt * tt) % p;
            i += 1;
        }
        let b = pow_mod_u64_raw(c, 1u64 << (m - i - 1), p);
        m = i;
        c = (b * b) % p;
        t = (t * c) % p;
        r = (r * b) % p;
    }
    Some(r.min(p - r))
}

/// Precomputed quadratic character (`chi[a] in {-1, 0, +1}`) and canonical square root
/// (`sqrt[a] <= (p-1)/2`) table for moderate primes `p <= 131_072`, with Tonelli-Shanks fallback.
#[derive(Clone, Debug)]
pub struct QuadTable {
    pub p: u64,
    pub chi: Vec<i8>,
    pub sqrt: Vec<u32>,
    ts_params: Option<(u32, u64, u64)>,
}

impl QuadTable {
    pub fn new_counted(p: u64, ops: &mut OpCount) -> Self {
        if p <= 131_072 {
            let mut chi = vec![-1i8; p as usize];
            chi[0] = 0;
            let mut sqrt = vec![0u32; p as usize];
            for y in 1..=(p - 1) / 2 {
                ops.fsqr += 1;
                let sq = ((y * y) % p) as usize;
                chi[sq] = 1;
                sqrt[sq] = y as u32;
            }
            Self {
                p,
                chi,
                sqrt,
                ts_params: None,
            }
        } else {
            let fp = Fp::new(p);
            let ts_params = if p % 4 == 1 {
                let (mut q, mut s) = (p - 1, 0u32);
                while q.is_multiple_of(2) {
                    q /= 2;
                    s += 1;
                }
                let mut z = 2u64;
                while fp.pow(z, (p - 1) / 2, ops) != p - 1 {
                    z += 1;
                }
                let c0 = fp.pow(z, q, ops);
                Some((s, q, c0))
            } else {
                None
            };
            Self {
                p,
                chi: Vec::new(),
                sqrt: Vec::new(),
                ts_params,
            }
        }
    }

    #[inline]
    pub fn legendre(&self, a: u64, ops: &mut OpCount) -> i8 {
        let a = a % self.p;
        if !self.chi.is_empty() {
            self.chi[a as usize]
        } else if a == 0 {
            0
        } else {
            let fp = Fp::new(self.p);
            let l = fp.pow(a, (self.p - 1) / 2, ops);
            if l == 1 {
                1
            } else {
                -1
            }
        }
    }

    /// Canonical square root `<= (p - 1)/2` if `a` is a square in `F_p`.
    #[inline]
    pub fn sqrt_opt(&self, a: u64, ops: &mut OpCount) -> Option<u64> {
        let a = a % self.p;
        if !self.chi.is_empty() {
            let ch = self.chi[a as usize];
            if ch < 0 {
                None
            } else {
                Some(self.sqrt[a as usize] as u64)
            }
        } else {
            if a == 0 {
                return Some(0);
            }
            if self.legendre(a, ops) != 1 {
                return None;
            }
            let fp = Fp::new(self.p);
            let r = match self.ts_params {
                None => fp.pow(a, (self.p + 1) / 4, ops),
                Some((s, q, c0)) => {
                    let x = fp.pow(a, (q - 1) / 2, ops);
                    let mut r = fp.mul(a, x, ops);
                    let mut t = fp.mul(r, x, ops);
                    let (mut m, mut c) = (s, c0);
                    while t != 1 {
                        let (mut i, mut tt) = (0u32, t);
                        while tt != 1 {
                            tt = fp.sqr(tt, ops);
                            i += 1;
                        }
                        let mut b = c;
                        for _ in 0..(m - i - 1) {
                            b = fp.sqr(b, ops);
                        }
                        m = i;
                        c = fp.sqr(b, ops);
                        t = fp.mul(t, c, ops);
                        r = fp.mul(r, b, ops);
                    }
                    r
                }
            };
            Some(r.min(self.p - r))
        }
    }
}

// ── Subgroup scalar arithmetic modulo prime r (u128) ────────────────────────

#[inline]
pub fn add_mod_u128(a: u128, b: u128, r: u128) -> u128 {
    debug_assert!(a < r && b < r);
    let (s, over) = a.overflowing_add(b);
    if over || s >= r {
        s.wrapping_sub(r)
    } else {
        s
    }
}

#[inline]
pub fn sub_mod_u128(a: u128, b: u128, r: u128) -> u128 {
    debug_assert!(a < r && b < r);
    if a >= b {
        a - b
    } else {
        r - (b - a)
    }
}

#[inline]
pub fn neg_mod_u128(a: u128, r: u128) -> u128 {
    if a == 0 {
        0
    } else {
        r - (a % r)
    }
}

/// Overflow-safe `a * b mod r` for any `r < 2^126`, fast-pathed when `r < 2^64`.
#[inline]
pub fn mul_mod_u128(a: u128, b: u128, r: u128) -> u128 {
    let a = a % r;
    let b = b % r;
    if r <= (u64::MAX as u128) {
        (a * b) % r
    } else {
        let mut res = 0u128;
        let mut base = a;
        let mut exp = b;
        while exp > 0 {
            if exp & 1 == 1 {
                res = add_mod_u128(res, base, r);
            }
            exp >>= 1;
            if exp > 0 {
                base = add_mod_u128(base, base, r);
            }
        }
        res
    }
}

pub fn inv_mod_u128(a: u128, r: u128) -> u128 {
    let a = a % r;
    assert!(a != 0 && r > 1, "inv_mod_u128: zero operand");
    let (mut r0, mut r1) = (r as i128, a as i128);
    let (mut t0, mut t1) = (0i128, 1i128);
    while r1 != 0 {
        let q = r0 / r1;
        (r0, r1) = (r1, r0 - q * r1);
        (t0, t1) = (t1, t0 - q * t1);
    }
    assert_eq!(r0, 1, "inv_mod_u128: gcd != 1");
    t0.rem_euclid(r as i128) as u128
}

/// Deterministic Miller-Rabin primality test for `u64` and `u128` (`n < 2^126`).
pub fn is_prime_u128(n: u128) -> bool {
    if n < 2 {
        return false;
    }
    const SMALL: [u128; 12] = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
    for &p in &SMALL {
        if n == p {
            return true;
        }
        if n.is_multiple_of(p) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while d.is_multiple_of(2) {
        d /= 2;
        s += 1;
    }
    let pow_mod = |mut base: u128, mut exp: u128| -> u128 {
        let mut acc = 1u128;
        base %= n;
        while exp > 0 {
            if exp & 1 == 1 {
                acc = mul_mod_u128(acc, base, n);
            }
            exp >>= 1;
            if exp > 0 {
                base = mul_mod_u128(base, base, n);
            }
        }
        acc
    };
    for &a in &SMALL {
        if a >= n {
            continue;
        }
        let mut x = pow_mod(a, d);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut comp = true;
        for _ in 1..s {
            x = mul_mod_u128(x, x, n);
            if x == n - 1 {
                comp = false;
                break;
            }
        }
        if comp {
            return false;
        }
    }
    true
}
