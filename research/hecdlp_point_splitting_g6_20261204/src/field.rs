//! Prime-field (`F_p`) and subgroup-scalar (`Z/rZ`, `u128`) arithmetic with exact op counters.

/// Exact operation ledger across curve arithmetic, point splitting, sieving, and linear algebra.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct OpCounter {
    pub fmul: u64,
    pub fsqr: u64,
    pub fadd: u64,
    pub finv: u64,
    pub group_ops: u64,
    pub la_fmul: u64,
    pub la_finv: u64,
}

impl OpCounter {
    #[inline]
    pub fn new() -> Self {
        Self::default()
    }

    /// Canonical field-product metric: `FPM = fmul + fsqr + 10 * finv`.
    #[inline]
    pub fn fpm(&self) -> u64 {
        self.fmul
            .saturating_add(self.fsqr)
            .saturating_add(10u64.saturating_mul(self.finv))
    }

    #[inline]
    pub fn merge(&mut self, other: &OpCounter) {
        self.fmul += other.fmul;
        self.fsqr += other.fsqr;
        self.fadd += other.fadd;
        self.finv += other.finv;
        self.group_ops += other.group_ops;
        self.la_fmul += other.la_fmul;
        self.la_finv += other.la_finv;
    }
}

/// Deterministic SplitMix64 stream (platform-independent, zero OS randomness).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Rng64 {
    state: u64,
}

impl Rng64 {
    pub fn new(seed: u64) -> Self {
        Self {
            state: seed ^ 0x9E37_79B9_7F4A_7C15,
        }
    }

    pub fn from_tagged(tag: &str, p: u64, seed: u64) -> Self {
        let mut h = 0xCBF2_9CE4_8422_2325u64;
        for &b in tag.as_bytes() {
            h ^= b as u64;
            h = h.wrapping_mul(0x0100_0000_01B3);
        }
        h ^= p.wrapping_mul(0xD6E8_FEB8_6659_FD93);
        h ^= seed.rotate_left(17);
        Self::new(h)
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
    pub fn next_u128(&mut self) -> u128 {
        ((self.next_u64() as u128) << 64) | (self.next_u64() as u128)
    }

    #[inline]
    pub fn range_u64(&mut self, upper: u64) -> u64 {
        debug_assert!(upper > 0);
        self.next_u64() % upper
    }

    #[inline]
    pub fn nonzero_mod_r(&mut self, r: u128) -> u128 {
        debug_assert!(r > 1);
        (self.next_u128() % (r - 1)) + 1
    }
}

#[inline]
pub fn fp_add(a: u64, b: u64, p: u64, ops: &mut OpCounter) -> u64 {
    ops.fadd += 1;
    let s = a + b;
    if s >= p {
        s - p
    } else {
        s
    }
}

#[inline]
pub fn fp_sub(a: u64, b: u64, p: u64, ops: &mut OpCounter) -> u64 {
    ops.fadd += 1;
    if a >= b {
        a - b
    } else {
        p - (b - a)
    }
}

#[inline]
pub fn fp_neg(a: u64, p: u64, ops: &mut OpCounter) -> u64 {
    if a == 0 {
        0
    } else {
        ops.fadd += 1;
        p - a
    }
}

#[inline]
pub fn fp_mul(a: u64, b: u64, p: u64, ops: &mut OpCounter) -> u64 {
    ops.fmul += 1;
    ((a as u128 * b as u128) % (p as u128)) as u64
}

#[inline]
pub fn fp_sqr(a: u64, p: u64, ops: &mut OpCounter) -> u64 {
    ops.fsqr += 1;
    ((a as u128 * a as u128) % (p as u128)) as u64
}

pub fn fp_inv(a: u64, p: u64, ops: &mut OpCounter) -> u64 {
    let a = a % p;
    assert!(a != 0, "fp_inv on zero");
    ops.finv += 1;
    let mut r0 = p as i128;
    let mut r1 = a as i128;
    let mut t0 = 0i128;
    let mut t1 = 1i128;
    while r1 != 0 {
        let q = r0 / r1;
        let rn = r0 - q * r1;
        r0 = r1;
        r1 = rn;
        let tn = t0 - q * t1;
        t0 = t1;
        t1 = tn;
    }
    debug_assert_eq!(r0, 1);
    t0.rem_euclid(p as i128) as u64
}

pub fn fp_pow(mut base: u64, mut exp: u64, p: u64, ops: &mut OpCounter) -> u64 {
    base %= p;
    let mut acc = 1u64 % p;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = fp_mul(acc, base, p, ops);
        }
        exp >>= 1;
        if exp > 0 {
            base = fp_sqr(base, p, ops);
        }
    }
    acc
}

/// Deterministic Tonelli-Shanks square root in `F_p` returning the canonical root in `0..=(p-1)/2`.
pub fn fp_sqrt(a: u64, p: u64, ops: &mut OpCounter) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if p == 2 {
        return Some(a);
    }
    if fp_pow(a, (p - 1) / 2, p, ops) != 1 {
        return None;
    }
    let r_raw = if p % 4 == 3 {
        fp_pow(a, (p + 1) / 4, p, ops)
    } else {
        let mut q = p - 1;
        let mut s = 0u32;
        while q.is_multiple_of(2) {
            q /= 2;
            s += 1;
        }
        let mut z = 2u64;
        while fp_pow(z, (p - 1) / 2, p, ops) != p - 1 {
            z += 1;
        }
        let mut m = s;
        let mut c = fp_pow(z, q, p, ops);
        let mut t = fp_pow(a, q, p, ops);
        let mut r = fp_pow(a, q.div_ceil(2), p, ops);
        while t != 1 {
            let mut i = 1u32;
            let mut tt = fp_sqr(t, p, ops);
            while tt != 1 {
                tt = fp_sqr(tt, p, ops);
                i += 1;
                if i >= m {
                    return None;
                }
            }
            let mut b = c;
            for _ in 0..(m - i - 1) {
                b = fp_sqr(b, p, ops);
            }
            m = i;
            c = fp_sqr(b, p, ops);
            t = fp_mul(t, c, p, ops);
            r = fp_mul(r, b, p, ops);
        }
        r
    };
    let r_alt = p - r_raw;
    Some(r_raw.min(r_alt))
}

/// Precompute Legendre symbols `0, +1, -1` for `0..p` in `O(p)` squarings.
pub fn build_legendre_table(p: u64, ops: &mut OpCounter) -> Vec<i8> {
    let mut tbl = vec![-1i8; p as usize];
    tbl[0] = 0;
    let half = (p - 1) / 2;
    for x in 1..=half {
        let sq = fp_sqr(x, p, ops);
        tbl[sq as usize] = 1;
    }
    tbl
}

/// Montgomery simultaneous batch inversion over `F_p`.
/// Zero entries are preserved as `0`; `W` nonzero entries cost `1 finv + 3*(W-1) fmul`.
pub fn fp_batch_invert(vals: &[u64], p: u64, ops: &mut OpCounter) -> Vec<u64> {
    let n = vals.len();
    let mut out = vec![0u64; n];
    let mut prefix = Vec::with_capacity(n);
    let mut nz_indices = Vec::with_capacity(n);
    let mut acc = 1u64;
    for (i, &v) in vals.iter().enumerate() {
        let vm = v % p;
        if vm != 0 {
            if !nz_indices.is_empty() {
                acc = fp_mul(acc, vm, p, ops);
            } else {
                acc = vm;
            }
            prefix.push(acc);
            nz_indices.push(i);
        }
    }
    if nz_indices.is_empty() {
        return out;
    }
    let mut inv_acc = fp_inv(acc, p, ops);
    for k in (1..nz_indices.len()).rev() {
        let idx = nz_indices[k];
        let vm = vals[idx] % p;
        out[idx] = fp_mul(inv_acc, prefix[k - 1], p, ops);
        inv_acc = fp_mul(inv_acc, vm, p, ops);
    }
    out[nz_indices[0]] = inv_acc;
    out
}

// ── Subgroup scalar arithmetic modulo `r: u128` ─────────────────────────

#[inline]
pub fn r_add(a: u128, b: u128, r: u128, ops: &mut OpCounter) -> u128 {
    ops.fadd += 1;
    let a = a % r;
    let b = b % r;
    let diff = r - b;
    if a >= diff {
        a - diff
    } else {
        a + b
    }
}

#[inline]
pub fn r_sub(a: u128, b: u128, r: u128, ops: &mut OpCounter) -> u128 {
    ops.fadd += 1;
    let a = a % r;
    let b = b % r;
    if a >= b {
        a - b
    } else {
        r - (b - a)
    }
}

#[inline]
pub fn r_neg(a: u128, r: u128, ops: &mut OpCounter) -> u128 {
    let a = a % r;
    if a == 0 {
        0
    } else {
        ops.fadd += 1;
        r - a
    }
}

/// Overflow-safe modular multiplication `(a * b) mod r` for any `r < 2^127`.
#[inline]
pub fn r_mul(a: u128, b: u128, r: u128, ops: &mut OpCounter) -> u128 {
    ops.fmul += 1;
    ops.la_fmul += 1;
    let mut a = a % r;
    let mut b = b % r;
    if let Some(prod) = a.checked_mul(b) {
        return prod % r;
    }
    let mut res = 0u128;
    while b > 0 {
        if b & 1 == 1 {
            let diff = r - a;
            res = if res >= diff { res - diff } else { res + a };
        }
        b >>= 1;
        if b > 0 {
            let diff = r - a;
            a = if a >= diff { a - diff } else { a + a };
        }
    }
    res
}

/// Extended Euclidean modular inverse in `Z/rZ` for any `r < 2^127` with `gcd(a, r) == 1`.
pub fn r_inv(a: u128, r: u128, ops: &mut OpCounter) -> u128 {
    let a = a % r;
    assert!(a != 0, "r_inv on zero");
    ops.finv += 1;
    ops.la_finv += 1;
    let mut r0 = r;
    let mut r1 = a;
    // Maintain t_i in [0, r) with r_i == t_i * a (mod r).
    let mut t0 = 0u128;
    let mut t1 = 1u128;
    let mut dummy = OpCounter::new();
    while r1 != 0 {
        let q = r0 / r1;
        let rn = r0 % r1;
        r0 = r1;
        r1 = rn;
        let qt1 = r_mul(q % r, t1, r, &mut dummy);
        let tn = if t0 >= qt1 { t0 - qt1 } else { r - (qt1 - t0) };
        t0 = t1;
        t1 = tn;
    }
    assert_eq!(r0, 1, "r_inv non-coprime input");
    t0
}
