//! Exact prime-field (`F_p`), subgroup-scalar (`Z/rZ`, `u128`), PRNG, and operation counting
//! primitives for Genus-5 (`g = 5`) hyperelliptic curve index calculus.

/// Exact field and modular operation counter.
///
/// Primary cost metric across the campaign:
/// `FPM = fmul + fsqr + 10 * finv`.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct OpCounter {
    pub fmul: u64,
    pub fsqr: u64,
    pub fadd: u64,
    pub finv: u64,
}

impl OpCounter {
    #[inline]
    pub const fn fpm(&self) -> u64 {
        self.fmul + self.fsqr + 10 * self.finv
    }

    #[inline]
    pub fn add_assign(&mut self, other: OpCounter) {
        self.fmul += other.fmul;
        self.fsqr += other.fsqr;
        self.fadd += other.fadd;
        self.finv += other.finv;
    }

    #[inline]
    pub fn delta_since(&self, earlier: OpCounter) -> OpCounter {
        OpCounter {
            fmul: self.fmul.saturating_sub(earlier.fmul),
            fsqr: self.fsqr.saturating_sub(earlier.fsqr),
            fadd: self.fadd.saturating_sub(earlier.fadd),
            finv: self.finv.saturating_sub(earlier.finv),
        }
    }
}

/// Deterministic SplitMix64 pseudorandom number generator (zero external dependencies).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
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
    pub fn next_u128(&mut self) -> u128 {
        let hi = u128::from(self.next_u64());
        let lo = u128::from(self.next_u64());
        (hi << 64) | lo
    }

    #[inline]
    pub fn gen_range_u64(&mut self, bound: u64) -> u64 {
        debug_assert!(bound > 0);
        self.next_u64() % bound
    }

    #[inline]
    pub fn gen_range_usize(&mut self, bound: usize) -> usize {
        debug_assert!(bound > 0);
        (self.next_u64() as usize) % bound
    }

    #[inline]
    pub fn gen_bool(&mut self) -> bool {
        (self.next_u64() & 1) == 1
    }

    #[inline]
    pub fn gen_nonzero_mod_r(&mut self, r: u128) -> u128 {
        debug_assert!(r > 1);
        1 + (self.next_u128() % (r - 1))
    }
}

#[inline]
pub const fn mix64(mut z: u64) -> u64 {
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

// ── Counted F_p arithmetic (odd prime p < 2^31) ─────────────────────────

#[inline]
pub fn fp_add(p: u64, a: u64, b: u64, ops: &mut OpCounter) -> u64 {
    ops.fadd += 1;
    let s = a + b;
    if s >= p {
        s - p
    } else {
        s
    }
}

#[inline]
pub fn fp_sub(p: u64, a: u64, b: u64, ops: &mut OpCounter) -> u64 {
    ops.fadd += 1;
    if a >= b {
        a - b
    } else {
        a + p - b
    }
}

#[inline]
pub fn fp_neg(p: u64, a: u64, ops: &mut OpCounter) -> u64 {
    if a == 0 {
        0
    } else {
        ops.fadd += 1;
        p - a
    }
}

#[inline]
pub fn fp_mul(p: u64, a: u64, b: u64, ops: &mut OpCounter) -> u64 {
    ops.fmul += 1;
    (a * b) % p
}

#[inline]
pub fn fp_sqr(p: u64, a: u64, ops: &mut OpCounter) -> u64 {
    ops.fsqr += 1;
    (a * a) % p
}

#[inline]
pub fn fp_inv(p: u64, a: u64, ops: &mut OpCounter) -> u64 {
    debug_assert!(a != 0 && a < p);
    ops.finv += 1;
    inv_mod_u64_uncounted(a, p)
}

#[inline]
pub fn fp_pow(p: u64, mut base: u64, mut exp: u64, ops: &mut OpCounter) -> u64 {
    let mut acc = 1u64;
    base %= p;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = fp_mul(p, acc, base, ops);
        }
        exp >>= 1;
        if exp > 0 {
            base = fp_sqr(p, base, ops);
        }
    }
    acc
}

/// Montgomery batch inversion over `F_p`: inverts `k` non-zero elements in
/// `1 finv + 3*(k - 1) fmul`.
pub fn fp_batch_inv(p: u64, vals: &[u64], ops: &mut OpCounter) -> Vec<u64> {
    let k = vals.len();
    if k == 0 {
        return Vec::new();
    }
    let mut prefix = Vec::with_capacity(k);
    let mut acc = vals[0];
    debug_assert!(acc != 0);
    prefix.push(acc);
    for &v in &vals[1..] {
        debug_assert!(v != 0);
        acc = fp_mul(p, acc, v, ops);
        prefix.push(acc);
    }
    let mut inv_acc = fp_inv(p, acc, ops);
    let mut out = vec![0u64; k];
    for i in (1..k).rev() {
        out[i] = fp_mul(p, inv_acc, prefix[i - 1], ops);
        inv_acc = fp_mul(p, inv_acc, vals[i], ops);
    }
    out[0] = inv_acc;
    out
}

// ── Uncounted setup helpers ──────────────────────────────────────────────

#[inline]
pub fn inv_mod_u64_uncounted(a: u64, p: u64) -> u64 {
    let (mut r0, mut r1) = (p as i64, (a % p) as i64);
    let (mut t0, mut t1) = (0i64, 1i64);
    while r1 != 0 {
        let q = r0 / r1;
        (r0, r1) = (r1, r0 - q * r1);
        (t0, t1) = (t1, t0 - q * t1);
    }
    debug_assert_eq!(r0, 1, "element not invertible mod p");
    t0.rem_euclid(p as i64) as u64
}

#[inline]
pub fn pow_mod_u64_uncounted(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut acc = 1u64;
    base %= p;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = (acc * base) % p;
        }
        base = (base * base) % p;
        exp >>= 1;
    }
    acc
}

/// Tonelli-Shanks square root modulo an odd prime `p`, returning the canonical root
/// `y <= (p - 1) / 2` when `a` is a quadratic residue.
pub fn sqrt_mod_uncounted(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if pow_mod_u64_uncounted(a, (p - 1) / 2, p) != 1 {
        return None;
    }
    let r = if p % 4 == 3 {
        pow_mod_u64_uncounted(a, p.div_ceil(4), p)
    } else {
        let mut q = p - 1;
        let mut s = 0u32;
        while q.is_multiple_of(2) {
            q /= 2;
            s += 1;
        }
        let mut z = 2u64;
        while pow_mod_u64_uncounted(z, (p - 1) / 2, p) != p - 1 {
            z += 1;
        }
        let mut m = s;
        let mut c = pow_mod_u64_uncounted(z, q, p);
        let mut t = pow_mod_u64_uncounted(a, q, p);
        let mut r = pow_mod_u64_uncounted(a, q.div_ceil(2), p);
        while t != 1 {
            let mut i = 0u32;
            let mut tt = t;
            while tt != 1 {
                tt = (tt * tt) % p;
                i += 1;
            }
            let b = pow_mod_u64_uncounted(c, 1u64 << (m - i - 1), p);
            m = i;
            c = (b * b) % p;
            t = (t * c) % p;
            r = (r * b) % p;
        }
        r
    };
    Some(r.min(p - r))
}

/// Precomputed Legendre character and square-root lookup tables for small primes `p`.
#[derive(Clone, Debug)]
pub struct FieldTables {
    pub p: u64,
    /// `0` at `0`, `+1` on quadratic residues, `-1` on quadratic non-residues.
    pub chi: Vec<i8>,
    /// Canonical square root `y <= (p - 1) / 2` for residues (`0` otherwise).
    pub sqrt: Vec<u32>,
    pub inv2: u64,
}

impl FieldTables {
    pub fn new(p: u64) -> Self {
        let mut chi = vec![-1i8; p as usize];
        let mut sqrt = vec![0u32; p as usize];
        chi[0] = 0;
        for y in 1..=((p - 1) / 2) {
            let sq = ((y * y) % p) as usize;
            chi[sq] = 1;
            sqrt[sq] = y as u32;
        }
        Self {
            p,
            chi,
            sqrt,
            inv2: p.div_ceil(2),
        }
    }
}

// ── Counted modular arithmetic in Z/rZ (`r: u128` prime) ─────────────────

#[inline]
pub fn mod_r_add(r: u128, a: u128, b: u128, ops: &mut OpCounter) -> u128 {
    ops.fadd += 1;
    let diff = r - b;
    if a >= diff {
        a - diff
    } else {
        a + b
    }
}

#[inline]
pub fn mod_r_sub(r: u128, a: u128, b: u128, ops: &mut OpCounter) -> u128 {
    ops.fadd += 1;
    if a >= b {
        a - b
    } else {
        r - (b - a)
    }
}

#[inline]
pub fn mod_r_neg(r: u128, a: u128, ops: &mut OpCounter) -> u128 {
    if a == 0 {
        0
    } else {
        ops.fadd += 1;
        r - a
    }
}

#[inline]
pub fn mul_mod_u128_uncounted(a: u128, b: u128, m: u128) -> u128 {
    let a = a % m;
    let b = b % m;
    if a < (1u128 << 64) && b < (1u128 << 64) {
        return (a * b) % m;
    }
    let mut res = 0u128;
    let mut x = a;
    let mut y = b;
    while y > 0 {
        if (y & 1) == 1 {
            let diff = m - x;
            res = if res >= diff { res - diff } else { res + x };
        }
        y >>= 1;
        if y > 0 {
            let diff = m - x;
            x = if x >= diff { x - diff } else { x + x };
        }
    }
    res
}

#[inline]
pub fn mod_r_mul(r: u128, a: u128, b: u128, ops: &mut OpCounter) -> u128 {
    ops.fmul += 1;
    mul_mod_u128_uncounted(a, b, r)
}

#[inline]
pub fn mod_r_sqr(r: u128, a: u128, ops: &mut OpCounter) -> u128 {
    ops.fsqr += 1;
    mul_mod_u128_uncounted(a, a, r)
}

pub fn inv_mod_u128_uncounted(a: u128, m: u128) -> Option<u128> {
    let a = a % m;
    if a == 0 {
        return None;
    }
    // Unsigned binary / Euclidean extended GCD avoiding signed i128 overflow.
    let (mut r0, mut r1) = (m, a);
    let (mut t0, mut t1) = (0u128, 1u128);
    let (mut sign0, mut sign1) = (false, false); // false = +, true = -
    while r1 != 0 {
        let q = r0 / r1;
        let r2 = r0 % r1;
        r0 = r1;
        r1 = r2;
        // (t0_signed) - q * (t1_signed) mod m
        let qt1 = mul_mod_u128_uncounted(q % m, t1, m);
        let v0 = if sign0 && t0 != 0 { m - t0 } else { t0 };
        let v1 = if sign1 && qt1 != 0 { m - qt1 } else { qt1 };
        let next = if v0 >= v1 { v0 - v1 } else { m - (v1 - v0) };
        t0 = t1;
        sign0 = sign1;
        t1 = next;
        sign1 = false;
    }
    if r0 != 1 {
        return None;
    }
    Some(if sign0 && t0 != 0 { m - t0 } else { t0 })
}

#[inline]
pub fn mod_r_inv(r: u128, a: u128, ops: &mut OpCounter) -> Option<u128> {
    ops.finv += 1;
    inv_mod_u128_uncounted(a, r)
}

// ── Primality testing and exact u128 integer factorization (setup only) ──

pub fn pow_mod_u128_uncounted(mut base: u128, mut exp: u128, m: u128) -> u128 {
    let mut acc = 1u128 % m;
    base %= m;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = mul_mod_u128_uncounted(acc, base, m);
        }
        exp >>= 1;
        if exp > 0 {
            base = mul_mod_u128_uncounted(base, base, m);
        }
    }
    acc
}

pub fn is_prime_u64(n: u64) -> bool {
    is_prime_u128(u128::from(n))
}

/// Miller-Rabin primality check across deterministic bases (exact below 2^64 and strong BPSW-grade
/// across 12 bases for general `u128` group orders).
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
        d >>= 1;
        s += 1;
    }
    for &a in &SMALL {
        let mut x = pow_mod_u128_uncounted(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut composite = true;
        for _ in 1..s {
            x = mul_mod_u128_uncounted(x, x, n);
            if x == n - 1 {
                composite = false;
                break;
            }
        }
        if composite {
            return false;
        }
    }
    true
}

#[inline]
pub fn gcd_u128(mut a: u128, mut b: u128) -> u128 {
    while b != 0 {
        let r = a % b;
        a = b;
        b = r;
    }
    a
}

fn brent_factor_u128(n: u128) -> u128 {
    if n.is_multiple_of(2) {
        return 2;
    }
    if is_prime_u128(n) {
        return n;
    }
    for c in 1u128..256 {
        let mut y = 2u128;
        let mut r = 1u64;
        let mut q = 1u128;
        let m = 128u64;
        let mut g = 1u128;
        let mut ys = 2u128;
        let mut x = 2u128;
        let step = |v: u128| -> u128 {
            let sq = mul_mod_u128_uncounted(v, v, n);
            let s = sq + c;
            if s >= n {
                s - n
            } else {
                s
            }
        };
        while g == 1 {
            x = y;
            for _ in 0..r {
                y = step(y);
            }
            let mut k = 0u64;
            while k < r && g == 1 {
                ys = y;
                let lim = m.min(r - k);
                for _ in 0..lim {
                    y = step(y);
                    let diff = x.abs_diff(y);
                    q = mul_mod_u128_uncounted(q, diff, n);
                }
                g = gcd_u128(q, n);
                k += m;
            }
            r <<= 1;
        }
        if g == n {
            loop {
                ys = step(ys);
                g = gcd_u128(x.abs_diff(ys), n);
                if g > 1 {
                    break;
                }
            }
        }
        if g > 1 && g < n {
            return g;
        }
    }
    n
}

/// Complete prime factorization of `n: u128` sorted ascending (for setup subgroup certification).
pub fn prime_factors_u128(mut n: u128) -> Vec<u128> {
    let mut out = Vec::new();
    let mut d = 2u128;
    while d <= 10_000 && d * d <= n {
        if n.is_multiple_of(d) {
            out.push(d);
            while n.is_multiple_of(d) {
                n /= d;
            }
        }
        d += if d == 2 { 1 } else { 2 };
    }
    let mut stack = Vec::new();
    if n > 1 {
        stack.push(n);
    }
    while let Some(cur) = stack.pop() {
        if cur <= 1 {
            continue;
        }
        if is_prime_u128(cur) {
            out.push(cur);
            continue;
        }
        let f = brent_factor_u128(cur);
        stack.push(f);
        stack.push(cur / f);
    }
    out.sort_unstable();
    out.dedup();
    out
}

/// Largest prime divisor `r | n` with `(h = n / r, r)`.
pub fn largest_prime_subgroup(n: u128) -> (u128, u128) {
    let factors = prime_factors_u128(n);
    let r = *factors.last().expect("n >= 2 has a prime divisor");
    (n / r, r)
}
