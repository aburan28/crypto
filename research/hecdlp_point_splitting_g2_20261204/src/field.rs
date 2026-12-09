//! Prime-field arithmetic, exact operation counters (`FPM`), Montgomery batch
//! inversion, Legendre/sqrt oracles, and deterministic PRNG utilities.

use std::ops::{Add, AddAssign};

/// Exact field-operation counter with standard `FPM = fmul + fsqr + 10 * finv`.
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
    pub const fn fpm(&self) -> u64 {
        self.fmul + self.fsqr + 10 * self.finv
    }

    #[inline]
    pub const fn delta_since(&self, earlier: Self) -> Self {
        Self {
            fmul: self.fmul - earlier.fmul,
            fsqr: self.fsqr - earlier.fsqr,
            fadd: self.fadd - earlier.fadd,
            finv: self.finv - earlier.finv,
        }
    }
}

impl Add for OpCount {
    type Output = Self;

    #[inline]
    fn add(self, rhs: Self) -> Self::Output {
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

#[inline]
pub fn fadd(p: u64, a: u64, b: u64, ops: &mut OpCount) -> u64 {
    debug_assert!(a < p && b < p);
    ops.fadd += 1;
    let rem = p - b;
    if a >= rem {
        a - rem
    } else {
        a + b
    }
}

#[inline]
pub fn fsub(p: u64, a: u64, b: u64, ops: &mut OpCount) -> u64 {
    debug_assert!(a < p && b < p);
    ops.fadd += 1;
    if a >= b {
        a - b
    } else {
        a + (p - b)
    }
}

#[inline]
pub fn fneg(p: u64, a: u64, ops: &mut OpCount) -> u64 {
    debug_assert!(a < p);
    if a == 0 {
        0
    } else {
        ops.fadd += 1;
        p - a
    }
}

#[inline]
pub fn fdbl(p: u64, a: u64, ops: &mut OpCount) -> u64 {
    fadd(p, a, a, ops)
}

#[inline]
pub fn fmul(p: u64, a: u64, b: u64, ops: &mut OpCount) -> u64 {
    debug_assert!(a < p && b < p);
    ops.fmul += 1;
    ((a as u128 * b as u128) % (p as u128)) as u64
}

#[inline]
pub fn fsqr(p: u64, a: u64, ops: &mut OpCount) -> u64 {
    debug_assert!(a < p);
    ops.fsqr += 1;
    ((a as u128 * a as u128) % (p as u128)) as u64
}

/// Extended Euclidean modular inverse modulo `p` (prime `p < 2^63`), charged as `1 finv`.
#[inline]
pub fn finv(p: u64, a: u64, ops: &mut OpCount) -> u64 {
    debug_assert!(a != 0 && a < p);
    ops.finv += 1;
    inv_uncounted(p, a)
}

#[inline]
pub fn inv_uncounted(p: u64, a: u64) -> u64 {
    debug_assert!(a != 0 && a < p);
    let mut r0 = p as i128;
    let mut r1 = a as i128;
    let mut t0 = 0i128;
    let mut t1 = 1i128;
    while r1 != 0 {
        let q = r0 / r1;
        let nr = r0 - q * r1;
        r0 = r1;
        r1 = nr;
        let nt = t0 - q * t1;
        t0 = t1;
        t1 = nt;
    }
    debug_assert_eq!(r0, 1, "modulus p={p} and a={a} must be coprime");
    t0.rem_euclid(p as i128) as u64
}

/// Counted binary exponentiation `base^exp mod p`.
pub fn fpow(p: u64, mut base: u64, mut exp: u64, ops: &mut OpCount) -> u64 {
    base %= p;
    if exp == 0 {
        return 1 % p;
    }
    let mut acc = 1u64;
    let mut first = true;
    while exp > 0 {
        if (exp & 1) == 1 {
            if first {
                acc = base;
                first = false;
            } else {
                acc = fmul(p, acc, base, ops);
            }
        }
        exp >>= 1;
        if exp > 0 {
            base = fsqr(p, base, ops);
        }
    }
    acc
}

pub fn pow_uncounted(p: u64, mut base: u64, mut exp: u64) -> u64 {
    base %= p;
    let mut acc = 1u64;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = ((acc as u128 * base as u128) % (p as u128)) as u64;
        }
        base = ((base as u128 * base as u128) % (p as u128)) as u64;
        exp >>= 1;
    }
    acc
}

/// Montgomery batch inversion over `F_p`.
///
/// For `W` non-zero elements, uses `1 finv + 3*(W - 1) fmul`.
/// Any zero entry in `vals` is mapped to `0` in `out` without corrupting non-zero lanes.
pub fn batch_inv(p: u64, vals: &[u64], out: &mut [u64], ops: &mut OpCount) {
    assert_eq!(vals.len(), out.len());
    let n = vals.len();
    if n == 0 {
        return;
    }
    // Fast path when all entries are non-zero (typical W-lane walk or sieve).
    if vals.iter().all(|&v| v != 0) {
        if n == 1 {
            out[0] = finv(p, vals[0], ops);
            return;
        }
        out[0] = vals[0];
        for i in 1..n {
            out[i] = fmul(p, out[i - 1], vals[i], ops);
        }
        let mut inv_acc = finv(p, out[n - 1], ops);
        for i in (1..n).rev() {
            let v_i = vals[i];
            out[i] = fmul(p, inv_acc, out[i - 1], ops);
            inv_acc = fmul(p, inv_acc, v_i, ops);
        }
        out[0] = inv_acc;
        return;
    }

    // General path skipping zero entries cleanly.
    let mut nz_idx = Vec::with_capacity(n);
    let mut pref = Vec::with_capacity(n);
    for (i, &v) in vals.iter().enumerate() {
        if v == 0 {
            out[i] = 0;
        } else {
            if let Some(&last) = pref.last() {
                pref.push(fmul(p, last, v, ops));
            } else {
                pref.push(v);
            }
            nz_idx.push(i);
        }
    }
    let k = nz_idx.len();
    if k == 0 {
        return;
    }
    if k == 1 {
        out[nz_idx[0]] = finv(p, vals[nz_idx[0]], ops);
        return;
    }
    let mut inv_acc = finv(p, pref[k - 1], ops);
    for j in (1..k).rev() {
        let idx = nz_idx[j];
        out[idx] = fmul(p, inv_acc, pref[j - 1], ops);
        inv_acc = fmul(p, inv_acc, vals[idx], ops);
    }
    out[nz_idx[0]] = inv_acc;
}

/// Precomputed quadratic character `chi` and canonical square-root table `sqrt_tab`
/// (`0 <= y <= (p - 1)/2`) for small-to-medium prime fields, with setup fully charged.
#[derive(Clone, Debug)]
pub struct FieldTables {
    pub p: u64,
    pub inv2: u64,
    pub chi: Vec<i8>,
    pub sqrt_tab: Vec<u32>,
}

impl FieldTables {
    pub fn new_counted(p: u64, ops: &mut OpCount) -> Self {
        assert!(p >= 3 && (p & 1) == 1);
        let len = p as usize;
        let mut chi = vec![-1i8; len];
        let mut sqrt_tab = vec![0u32; len];
        chi[0] = 0;
        let half = (p - 1) / 2;
        for y in 1..=half {
            let sq = fsqr(p, y, ops) as usize;
            chi[sq] = 1;
            sqrt_tab[sq] = y as u32;
        }
        Self {
            p,
            inv2: p.div_ceil(2),
            chi,
            sqrt_tab,
        }
    }
}

/// Space-`O(1)` counted Legendre + Tonelli-Shanks square-root oracle over `F_p`.
#[derive(Clone, Copy, Debug)]
pub struct TonelliShanks {
    pub p: u64,
    pub inv2: u64,
    s: u32,
    q_odd: u64,
    c0: u64,
}

impl TonelliShanks {
    pub fn new_counted(p: u64, ops: &mut OpCount) -> Self {
        assert!(p >= 3 && (p & 1) == 1);
        let mut q_odd = p - 1;
        let mut s = 0u32;
        while (q_odd & 1) == 0 {
            q_odd >>= 1;
            s += 1;
        }
        let c0 = if p % 4 == 3 {
            0
        } else {
            let mut z = 2u64;
            while fpow(p, z, (p - 1) / 2, ops) != p - 1 {
                z += 1;
            }
            fpow(p, z, q_odd, ops)
        };
        Self {
            p,
            inv2: p.div_ceil(2),
            s,
            q_odd,
            c0,
        }
    }

    #[inline]
    pub fn legendre(&self, a: u64, ops: &mut OpCount) -> i8 {
        if a == 0 {
            return 0;
        }
        let l = fpow(self.p, a, (self.p - 1) / 2, ops);
        if l == 1 {
            1
        } else {
            -1
        }
    }

    /// Canonical square root `0 <= y <= (p - 1)/2` of a known residue `a` (or `0` for `a = 0`).
    pub fn sqrt_known_square(&self, a: u64, ops: &mut OpCount) -> u64 {
        let p = self.p;
        if a == 0 {
            return 0;
        }
        let raw = if p % 4 == 3 {
            fpow(p, a, (p + 1) / 4, ops)
        } else {
            let x = if self.q_odd == 1 {
                1
            } else {
                fpow(p, a, (self.q_odd - 1) / 2, ops)
            };
            let mut r = fmul(p, a, x, ops);
            let mut t = fmul(p, r, x, ops);
            let mut m = self.s;
            let mut c = self.c0;
            while t != 1 {
                let mut i = 0u32;
                let mut tt = t;
                while tt != 1 {
                    tt = fsqr(p, tt, ops);
                    i += 1;
                }
                let mut b = c;
                for _ in 0..(m - i - 1) {
                    b = fsqr(p, b, ops);
                }
                m = i;
                c = fsqr(p, b, ops);
                t = fmul(p, t, c, ops);
                r = fmul(p, r, b, ops);
            }
            r
        };
        if raw > (p - 1) / 2 {
            fneg(p, raw, ops)
        } else {
            raw
        }
    }
}

pub fn sqrt_uncounted(p: u64, a: u64) -> Option<u64> {
    if a == 0 {
        return Some(0);
    }
    if pow_uncounted(p, a, (p - 1) / 2) != 1 {
        return None;
    }
    let mut ops = OpCount::ZERO;
    let ts = TonelliShanks::new_counted(p, &mut ops);
    Some(ts.sqrt_known_square(a, &mut ops))
}

/// Deterministic SplitMix64 PRNG (zero external dependencies).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Rng64 {
    state: u64,
}

impl Rng64 {
    #[inline]
    pub const fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    #[inline]
    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        mix64(self.state)
    }

    #[inline]
    pub fn gen_range(&mut self, bound: u64) -> u64 {
        assert!(bound > 0);
        // Unbiased rejection sampling in u64.
        let zone = u64::MAX - (u64::MAX % bound);
        loop {
            let v = self.next_u64();
            if v < zone {
                return v % bound;
            }
        }
    }
}

#[inline]
pub const fn mix64(mut z: u64) -> u64 {
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

/// Deterministic Miller-Rabin primality test for all `u64`.
pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for p in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == p {
            return true;
        }
        if n.is_multiple_of(p) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while (d & 1) == 0 {
        d >>= 1;
        s += 1;
    }
    for a in [2u64, 325, 9375, 28178, 450775, 9780504, 1795265022] {
        let a_red = a % n;
        if a_red == 0 {
            continue;
        }
        let mut x = pow_uncounted(n, a_red, d);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut comp = true;
        for _ in 1..s {
            x = ((x as u128 * x as u128) % (n as u128)) as u64;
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

#[inline]
pub const fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let r = a % b;
        a = b;
        b = r;
    }
    a
}

/// Factor `n` by trial division + Miller-Rabin (fast for `#J(C_2)` up to `~2^50`).
/// Returns distinct prime factors sorted descending.
pub fn prime_factors_desc(mut n: u64) -> Vec<u64> {
    let mut out = Vec::new();
    if n < 2 {
        return out;
    }
    let mut d = 2u64;
    while d * d <= n {
        if n.is_multiple_of(d) {
            out.push(d);
            while n.is_multiple_of(d) {
                n /= d;
            }
            if is_prime_u64(n) {
                out.push(n);
                n = 1;
                break;
            }
        }
        d = if d == 2 { 3 } else { d + 2 };
    }
    if n > 1 {
        out.push(n);
    }
    out.sort_unstable_by(|a, b| b.cmp(a));
    out
}
