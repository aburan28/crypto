//! Prime-field arithmetic, exact `u128` / `U256` integers, PRNG, and operation counters.

use core::fmt;

/// Exact field and group operation counter.
///
/// The composite cost metric is `FPM = fmul + fsqr + 10 * finv`.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct OpCounter {
    pub fmul: u64,
    pub fsqr: u64,
    pub fadd: u64,
    pub finv: u64,
    pub cantor_adds: u64,
    pub cantor_dbls: u64,
}

impl OpCounter {
    #[inline]
    pub const fn new() -> Self {
        Self {
            fmul: 0,
            fsqr: 0,
            fadd: 0,
            finv: 0,
            cantor_adds: 0,
            cantor_dbls: 0,
        }
    }

    /// Equivalent field-product metric: `FPM = fmul + fsqr + 10 * finv`.
    #[inline]
    pub const fn fpm(&self) -> u64 {
        self.fmul + self.fsqr + 10 * self.finv
    }

    #[inline]
    pub fn accumulate(&mut self, other: &Self) {
        self.fmul += other.fmul;
        self.fsqr += other.fsqr;
        self.fadd += other.fadd;
        self.finv += other.finv;
        self.cantor_adds += other.cantor_adds;
        self.cantor_dbls += other.cantor_dbls;
    }
}

/// Cold stage-by-stage operation ledger for end-to-end HECDLP solves.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct PhaseOps {
    pub setup: OpCounter,
    pub relation: OpCounter,
    pub linalg: OpCounter,
    pub descent: OpCounter,
    pub verify: OpCounter,
}

impl PhaseOps {
    pub fn total(&self) -> OpCounter {
        let mut t = OpCounter::new();
        t.accumulate(&self.setup);
        t.accumulate(&self.relation);
        t.accumulate(&self.linalg);
        t.accumulate(&self.descent);
        t.accumulate(&self.verify);
        t
    }
}

/// Deterministic zero-dependency `SplitMix64` pseudo-random generator.
#[derive(Clone, Copy, Debug)]
pub struct Rng64 {
    state: u64,
}

impl Rng64 {
    #[inline]
    pub const fn new(seed: u64) -> Self {
        Self {
            state: seed ^ 0x9E37_79B9_7F4A_7C15,
        }
    }

    #[inline]
    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    #[inline]
    pub fn gen_range_u64(&mut self, upper: u64) -> u64 {
        assert!(upper > 0, "empty range");
        let zone = u64::MAX - (u64::MAX % upper);
        loop {
            let v = self.next_u64();
            if v < zone {
                return v % upper;
            }
        }
    }

    #[inline]
    pub fn gen_range_usize(&mut self, upper: usize) -> usize {
        self.gen_range_u64(upper as u64) as usize
    }

    pub fn gen_range_u128(&mut self, upper: u128) -> u128 {
        assert!(upper > 0, "empty range");
        if upper <= u64::MAX as u128 {
            return self.gen_range_u64(upper as u64) as u128;
        }
        let zone = u128::MAX - (u128::MAX % upper);
        loop {
            let hi = self.next_u64() as u128;
            let lo = self.next_u64() as u128;
            let v = (hi << 64) | lo;
            if v < zone {
                return v % upper;
            }
        }
    }
}

// ── Prime-field F_p arithmetic (odd prime p < 2^31) ─────────────────────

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
    ((a as u128 * b as u128) % (p as u128)) as u64
}

#[inline]
pub fn fp_sqr(p: u64, a: u64, ops: &mut OpCounter) -> u64 {
    ops.fsqr += 1;
    ((a as u128 * a as u128) % (p as u128)) as u64
}

#[inline]
pub fn fp_inv(p: u64, a: u64, ops: &mut OpCounter) -> u64 {
    let a_red = a % p;
    assert!(a_red != 0, "division by zero in F_p");
    ops.finv += 1;
    let mut t: i64 = 0;
    let mut new_t: i64 = 1;
    let mut r: i64 = p as i64;
    let mut new_r: i64 = a_red as i64;
    while new_r != 0 {
        let q = r / new_r;
        let tmp_t = t - q * new_t;
        t = new_t;
        new_t = tmp_t;
        let tmp_r = r - q * new_r;
        r = new_r;
        new_r = tmp_r;
    }
    debug_assert_eq!(r, 1, "element not coprime to p");
    if t < 0 {
        (t + p as i64) as u64
    } else {
        t as u64
    }
}

pub fn fp_pow(p: u64, mut base: u64, mut exp: u64, ops: &mut OpCounter) -> u64 {
    base %= p;
    let mut acc = 1u64;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = fp_mul(p, acc, base, ops);
        }
        exp >>= 1;
        if exp > 0 {
            base = fp_sqr(p, base, ops);
        }
    }
    acc
}

/// Montgomery batch inversion: inverts all non-zero entries of `vals` in place
/// using `1 finv + 3 * (k - 1) fmul` where `k` is the count of non-zero entries.
/// Zero entries remain `0`.
pub fn fp_batch_inv(p: u64, vals: &mut [u64], prefix_buf: &mut Vec<u64>, ops: &mut OpCounter) {
    prefix_buf.clear();
    prefix_buf.reserve(vals.len());
    let mut acc = 1u64;
    let mut nz_count = 0usize;
    for &v in vals.iter() {
        let vr = v % p;
        prefix_buf.push(acc);
        if vr != 0 {
            if nz_count == 0 {
                acc = vr;
            } else {
                acc = fp_mul(p, acc, vr, ops);
            }
            nz_count += 1;
        }
    }
    if nz_count == 0 {
        return;
    }
    let mut inv_acc = fp_inv(p, acc, ops);
    let mut seen_nz = 0usize;
    for i in (0..vals.len()).rev() {
        let vr = vals[i] % p;
        if vr == 0 {
            vals[i] = 0;
        } else {
            seen_nz += 1;
            if seen_nz == nz_count {
                vals[i] = inv_acc;
            } else {
                let inv_vi = fp_mul(p, inv_acc, prefix_buf[i], ops);
                inv_acc = fp_mul(p, inv_acc, vr, ops);
                vals[i] = inv_vi;
            }
        }
    }
}

/// Precomputed quadratic character, canonical square roots, and `zeta_15` tables over `F_p`.
#[derive(Clone, Debug)]
pub struct FieldTables {
    pub p: u64,
    /// `chi2[x]` in `{-1, 0, 1}`.
    pub chi2: Vec<i8>,
    /// Canonical root `y in [0, (p-1)/2]` when `chi2[x] >= 0`, else `u64::MAX`.
    pub sqrt: Vec<u64>,
    /// Primitive root modulo `p`.
    pub prim_root: u64,
    /// Powers `[1, zeta, zeta^2, ..., zeta^14]` when `p == 1 (mod 30)`.
    pub zeta15_pows: Option<[u64; 15]>,
    /// Inverse powers `[1, zeta^-1, ..., zeta^-14]` when `p == 1 (mod 30)`.
    pub zeta15_inv_pows: Option<[u64; 15]>,
}

impl FieldTables {
    pub fn build(p: u64, setup_ops: &mut OpCounter) -> Self {
        assert!(p >= 3 && is_prime_u128(p as u128), "p must be an odd prime");
        let n = p as usize;
        let mut chi2 = vec![-1i8; n];
        let mut sqrt = vec![u64::MAX; n];
        chi2[0] = 0;
        sqrt[0] = 0;
        let half = (p - 1) / 2;
        for y in 1..=half {
            let sq = fp_sqr(p, y, setup_ops);
            chi2[sq as usize] = 1;
            sqrt[sq as usize] = y;
        }
        let g = find_primitive_root(p, setup_ops);
        let (zeta15_pows, zeta15_inv_pows) = if (p - 1).is_multiple_of(30) {
            let z = fp_pow(p, g, (p - 1) / 15, setup_ops);
            let z_inv = fp_inv(p, z, setup_ops);
            let mut pows = [1u64; 15];
            let mut invs = [1u64; 15];
            for k in 1..15 {
                pows[k] = fp_mul(p, pows[k - 1], z, setup_ops);
                invs[k] = fp_mul(p, invs[k - 1], z_inv, setup_ops);
            }
            (Some(pows), Some(invs))
        } else {
            (None, None)
        };
        Self {
            p,
            chi2,
            sqrt,
            prim_root: g,
            zeta15_pows,
            zeta15_inv_pows,
        }
    }
}

pub fn find_primitive_root(p: u64, ops: &mut OpCounter) -> u64 {
    let pm1 = (p - 1) as u128;
    let factors = prime_factors_unique_u128(pm1);
    'cand: for g in 2..p {
        for &q in &factors {
            if fp_pow(p, g, (pm1 / q) as u64, ops) == 1 {
                continue 'cand;
            }
        }
        return g;
    }
    unreachable!("every prime p >= 3 has a primitive root")
}

// ── Exact u128 modular & number-theoretic helpers ───────────────────────

#[inline]
pub fn add_mod_u128(a: u128, b: u128, m: u128) -> u128 {
    let ar = a % m;
    let br = b % m;
    if ar >= m - br {
        ar - (m - br)
    } else {
        ar + br
    }
}

#[inline]
pub fn sub_mod_u128(a: u128, b: u128, m: u128) -> u128 {
    let ar = a % m;
    let br = b % m;
    if ar >= br {
        ar - br
    } else {
        m - (br - ar)
    }
}

#[inline]
pub fn neg_mod_u128(a: u128, m: u128) -> u128 {
    let ar = a % m;
    if ar == 0 {
        0
    } else {
        m - ar
    }
}

/// Overflow-safe exact `(a * b) % m` for arbitrary `u128` modulus `m > 0`.
#[inline]
pub fn mul_mod_u128(a: u128, b: u128, m: u128) -> u128 {
    let mut x = a % m;
    let mut y = b % m;
    if x <= u64::MAX as u128 && y <= u64::MAX as u128 {
        return (x * y) % m;
    }
    let mut acc = 0u128;
    while y > 0 {
        if y & 1 == 1 {
            acc = add_mod_u128(acc, x, m);
        }
        y >>= 1;
        if y > 0 {
            x = add_mod_u128(x, x, m);
        }
    }
    acc
}

pub fn pow_mod_u128(mut base: u128, mut exp: u128, m: u128) -> u128 {
    if m == 1 {
        return 0;
    }
    base %= m;
    let mut acc = 1u128;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = mul_mod_u128(acc, base, m);
        }
        exp >>= 1;
        if exp > 0 {
            base = mul_mod_u128(base, base, m);
        }
    }
    acc
}

pub fn inv_mod_u128(a: u128, m: u128) -> Option<u128> {
    let ar = a % m;
    if ar == 0 {
        return None;
    }
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = m as i128;
    let mut new_r: i128 = ar as i128;
    while new_r != 0 {
        let q = r / new_r;
        let tmp_t = t - q * new_t;
        t = new_t;
        new_t = tmp_t;
        let tmp_r = r - q * new_r;
        r = new_r;
        new_r = tmp_r;
    }
    if r != 1 {
        return None;
    }
    if t < 0 {
        Some((t + m as i128) as u128)
    } else {
        Some(t as u128)
    }
}

pub fn gcd_u128(mut a: u128, mut b: u128) -> u128 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

/// Deterministic Miller-Rabin primality test for all `u128` integers up to `2^80`
/// (sufficient for all `#J(C_7)(F_p)` with `p <= 4096`).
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
    let s = d.trailing_zeros();
    d >>= s;
    for &a in &SMALL {
        let mut x = pow_mod_u128(a, d, n);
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

fn pollard_brent_factor_u128(n: u128) -> u128 {
    if n.is_multiple_of(2) {
        return 2;
    }
    let mut c = 1u128;
    loop {
        let mut y = 2u128;
        let mut r = 1u64;
        let mut q = 1u128;
        let mut g = 1u128;
        let mut ys = 2u128;
        let mut x = 2u128;
        let m = 128u64;
        while g == 1 {
            x = y;
            for _ in 0..r {
                y = add_mod_u128(mul_mod_u128(y, y, n), c, n);
            }
            let mut k = 0u64;
            while k < r && g == 1 {
                ys = y;
                let lim = m.min(r - k);
                for _ in 0..lim {
                    y = add_mod_u128(mul_mod_u128(y, y, n), c, n);
                    let diff = x.abs_diff(y);
                    q = mul_mod_u128(q, diff, n);
                }
                g = gcd_u128(q, n);
                k += m;
            }
            r <<= 1;
        }
        if g == n {
            loop {
                ys = add_mod_u128(mul_mod_u128(ys, ys, n), c, n);
                let diff = x.abs_diff(ys);
                g = gcd_u128(diff, n);
                if g > 1 {
                    break;
                }
            }
        }
        if g < n {
            return g;
        }
        c += 1;
    }
}

/// Complete prime factorization of `n > 0` sorted in ascending order (with multiplicity).
/// Note: used ONLY for factoring public curve group orders `#J(C_7)(F_p)` / `p - 1`, never on DLP targets.
pub fn factor_u128(mut n: u128) -> Vec<u128> {
    let mut out = Vec::new();
    let mut d = 2u128;
    while d * d <= n && d <= 1000 {
        while n.is_multiple_of(d) {
            out.push(d);
            n /= d;
        }
        d += if d == 2 { 1 } else { 2 };
    }
    if n > 1 {
        let mut stack = vec![n];
        while let Some(cur) = stack.pop() {
            if cur == 1 {
                continue;
            }
            if is_prime_u128(cur) {
                out.push(cur);
            } else {
                let f = pollard_brent_factor_u128(cur);
                stack.push(f);
                stack.push(cur / f);
            }
        }
    }
    out.sort_unstable();
    out
}

pub fn prime_factors_unique_u128(n: u128) -> Vec<u128> {
    let mut f = factor_u128(n);
    f.dedup();
    f
}

// ── Exact 256-bit unsigned integer U256 ([u64; 4], little-endian limbs) ─

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct U256(pub [u64; 4]);

impl U256 {
    pub const ZERO: Self = Self([0, 0, 0, 0]);
    pub const ONE: Self = Self([1, 0, 0, 0]);

    #[inline]
    pub const fn from_u64(v: u64) -> Self {
        Self([v, 0, 0, 0])
    }

    #[inline]
    pub const fn from_u128(v: u128) -> Self {
        Self([v as u64, (v >> 64) as u64, 0, 0])
    }

    #[inline]
    pub const fn to_u128(&self) -> Option<u128> {
        if self.0[2] != 0 || self.0[3] != 0 {
            None
        } else {
            Some((self.0[0] as u128) | ((self.0[1] as u128) << 64))
        }
    }

    #[inline]
    pub const fn is_zero(&self) -> bool {
        (self.0[0] | self.0[1] | self.0[2] | self.0[3]) == 0
    }

    pub const fn bit_len(&self) -> usize {
        if self.0[3] != 0 {
            256 - self.0[3].leading_zeros() as usize
        } else if self.0[2] != 0 {
            192 - self.0[2].leading_zeros() as usize
        } else if self.0[1] != 0 {
            128 - self.0[1].leading_zeros() as usize
        } else {
            64 - self.0[0].leading_zeros() as usize
        }
    }

    #[inline]
    pub const fn bit(&self, idx: usize) -> bool {
        if idx >= 256 {
            return false;
        }
        ((self.0[idx >> 6] >> (idx & 63)) & 1) == 1
    }

    pub fn add(&self, other: &Self) -> Self {
        let mut out = [0u64; 4];
        let mut carry = 0u128;
        for (o, (&a, &b)) in out.iter_mut().zip(self.0.iter().zip(other.0.iter())) {
            let s = (a as u128) + (b as u128) + carry;
            *o = s as u64;
            carry = s >> 64;
        }
        assert_eq!(carry, 0, "U256 overflow");
        Self(out)
    }

    pub fn mul_u128(&self, rhs: u128) -> Self {
        let r0 = rhs as u64;
        let r1 = (rhs >> 64) as u64;
        let mut acc = [0u128; 6];
        for i in 0..4 {
            acc[i] += (self.0[i] as u128) * (r0 as u128);
            acc[i + 1] += (self.0[i] as u128) * (r1 as u128);
        }
        let mut carry = 0u128;
        let mut out = [0u64; 4];
        for i in 0..6 {
            let cur = acc[i] + carry;
            if i < 4 {
                out[i] = cur as u64;
            } else {
                assert_eq!(cur as u64, 0, "U256 mul_u128 overflow");
            }
            carry = cur >> 64;
        }
        assert_eq!(carry, 0, "U256 mul_u128 high overflow");
        Self(out)
    }

    pub fn div_rem_u64(&self, divisor: u64) -> (Self, u64) {
        assert!(divisor > 0, "division by zero");
        let mut q = [0u64; 4];
        let mut rem = 0u128;
        for i in (0..4).rev() {
            let cur = (rem << 64) | (self.0[i] as u128);
            q[i] = (cur / (divisor as u128)) as u64;
            rem = cur % (divisor as u128);
        }
        (Self(q), rem as u64)
    }
}

impl fmt::Display for U256 {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if self.is_zero() {
            return write!(f, "0");
        }
        let mut cur = *self;
        let mut digits = Vec::new();
        while !cur.is_zero() {
            let (q, rem) = cur.div_rem_u64(10);
            digits.push((b'0' + rem as u8) as char);
            cur = q;
        }
        for ch in digits.into_iter().rev() {
            write!(f, "{ch}")?;
        }
        Ok(())
    }
}
