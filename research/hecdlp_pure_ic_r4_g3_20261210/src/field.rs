//! Counted prime-field (`F_p`) arithmetic, Karatsuba polynomial algebra,
//! subgroup scalar arithmetic (`Z/rZ`), and minimal multi-precision integer
//! arithmetic for multi-prime CRT rational reconstruction (R2-L4).

use std::cmp::Ordering;
use std::ops::{Add, AddAssign, Sub};

/// Exact operation counters with weighted cost `FPM = fmul + fsqr + 10 * finv`.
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

impl Sub for OpCount {
    type Output = Self;
    #[inline]
    fn sub(self, rhs: Self) -> Self {
        Self {
            fmul: self.fmul.saturating_sub(rhs.fmul),
            fsqr: self.fsqr.saturating_sub(rhs.fsqr),
            fadd: self.fadd.saturating_sub(rhs.fadd),
            finv: self.finv.saturating_sub(rhs.finv),
        }
    }
}

/// Deterministic SplitMix64 PRNG.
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

/// Counted arithmetic over `F_p` for odd prime `5 <= p < 2^31`.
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

    /// Montgomery simultaneous inversion: `1 finv + 3(k - 1) fmul` for `k >= 1`.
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

pub fn sqrt_mod_raw(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if pow_mod_u64_raw(a, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        let r = pow_mod_u64_raw(a, p.div_ceil(4), p);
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

/// Precomputed quadratic character (`chi`) and canonical square-root (`<= (p-1)/2`) table.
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
                Some((s, q, fp.pow(z, q, ops)))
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
            let l = Fp::new(self.p).pow(a, (self.p - 1) / 2, ops);
            if l == 1 {
                1
            } else {
                -1
            }
        }
    }

    #[inline]
    pub fn sqrt_opt(&self, a: u64, ops: &mut OpCount) -> Option<u64> {
        let a = a % self.p;
        if !self.chi.is_empty() {
            if self.chi[a as usize] < 0 {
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
                None => fp.pow(a, self.p.div_ceil(4), ops),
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

// ── Counted Polynomial Arithmetic over F_p (Karatsuba + Newton Division) ───

#[inline]
pub fn vpoly_trim(a: &mut Vec<u64>) {
    while a.last() == Some(&0) {
        a.pop();
    }
}

/// Schoolbook + Karatsuba polynomial multiplication over `F_p`, fully counted.
pub fn vpoly_mul(fp: Fp, a: &[u64], b: &[u64], ops: &mut OpCount) -> Vec<u64> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let na = a.len();
    let nb = b.len();
    if na.min(nb) <= 16 {
        let mut out = vec![0u64; na + nb - 1];
        for (i, &ai) in a.iter().enumerate() {
            if ai == 0 {
                continue;
            }
            for (j, &bj) in b.iter().enumerate() {
                let prod = fp.mul(ai, bj, ops);
                out[i + j] = fp.add(out[i + j], prod, ops);
            }
        }
        vpoly_trim(&mut out);
        return out;
    }
    let m = na.max(nb).div_ceil(2);
    let a0 = &a[..na.min(m)];
    let a1 = if na > m { &a[m..] } else { &[] };
    let b0 = &b[..nb.min(m)];
    let b1 = if nb > m { &b[m..] } else { &[] };

    let z0 = vpoly_mul(fp, a0, b0, ops);
    let z2 = vpoly_mul(fp, a1, b1, ops);

    let mut sa = vec![0u64; a0.len().max(a1.len())];
    for (i, &v) in a0.iter().enumerate() {
        sa[i] = v;
    }
    for (i, &v) in a1.iter().enumerate() {
        sa[i] = fp.add(sa[i], v, ops);
    }
    vpoly_trim(&mut sa);

    let mut sb = vec![0u64; b0.len().max(b1.len())];
    for (i, &v) in b0.iter().enumerate() {
        sb[i] = v;
    }
    for (i, &v) in b1.iter().enumerate() {
        sb[i] = fp.add(sb[i], v, ops);
    }
    vpoly_trim(&mut sb);

    let mut z1 = vpoly_mul(fp, &sa, &sb, ops);
    let z1_len = z1.len().max(z0.len()).max(z2.len());
    z1.resize(z1_len, 0);
    for (i, &v) in z0.iter().enumerate() {
        z1[i] = fp.sub(z1[i], v, ops);
    }
    for (i, &v) in z2.iter().enumerate() {
        z1[i] = fp.sub(z1[i], v, ops);
    }
    vpoly_trim(&mut z1);

    let mut out = vec![0u64; na + nb - 1];
    for (i, &v) in z0.iter().enumerate() {
        out[i] = fp.add(out[i], v, ops);
    }
    for (i, &v) in z1.iter().enumerate() {
        if i + m < out.len() {
            out[i + m] = fp.add(out[i + m], v, ops);
        }
    }
    for (i, &v) in z2.iter().enumerate() {
        if i + 2 * m < out.len() {
            out[i + 2 * m] = fp.add(out[i + 2 * m], v, ops);
        }
    }
    vpoly_trim(&mut out);
    out
}

/// Truncated power-series inverse `f^{-1} mod x^k` for `f[0] == 1` via Newton iteration.
fn vpoly_inv_mod_xk(fp: Fp, f: &[u64], k: usize, ops: &mut OpCount) -> Vec<u64> {
    debug_assert!(!f.is_empty() && f[0] == 1);
    let mut g = vec![1u64];
    let mut cur = 1usize;
    while cur < k {
        let next = (2 * cur).min(k);
        let f_trunc = &f[..f.len().min(next)];
        let fg = vpoly_mul(fp, f_trunc, &g, ops);
        let mut two_minus_fg = vec![0u64; next];
        two_minus_fg[0] = fp.sub(2 % fp.p, *fg.first().unwrap_or(&0), ops);
        for (i, slot) in two_minus_fg.iter_mut().enumerate().take(next).skip(1) {
            let v = *fg.get(i).unwrap_or(&0);
            *slot = fp.neg(v, ops);
        }
        vpoly_trim(&mut two_minus_fg);
        let mut g_next = vpoly_mul(fp, &g, &two_minus_fg, ops);
        if g_next.len() > next {
            g_next.truncate(next);
        }
        g = g_next;
        cur = next;
    }
    g
}

/// Exact remainder `a mod m` for monic `m` over `F_p`, using Newton-Karatsuba division
/// when `deg(a) >= deg(m) + 24` and tight schoolbook for smaller degrees.
pub fn vpoly_rem_monic(fp: Fp, a: &[u64], m: &[u64], ops: &mut OpCount) -> Vec<u64> {
    debug_assert!(!m.is_empty() && *m.last().unwrap() == 1);
    let dm = m.len() - 1;
    if a.len() <= dm {
        let mut out = a.to_vec();
        vpoly_trim(&mut out);
        return out;
    }
    let da = a.len() - 1;
    let dq = da - dm;
    if dq < 24 || dm < 24 {
        let mut r = a.to_vec();
        while r.len() > dm {
            let dr = r.len() - 1;
            let coef = r[dr];
            if coef != 0 {
                for j in 0..dm {
                    let prod = fp.mul(coef, m[j], ops);
                    r[dr - dm + j] = fp.sub(r[dr - dm + j], prod, ops);
                }
            }
            r.pop();
        }
        vpoly_trim(&mut r);
        return r;
    }
    // Fast Newton-Karatsuba division:
    // rev(q) = rev(a) * rev(m)^{-1} mod x^{dq + 1}
    let qlen = dq + 1;
    let mut rev_a = Vec::with_capacity(qlen);
    for i in 0..qlen {
        rev_a.push(a[da - i]);
    }
    let mut rev_m = Vec::with_capacity(qlen.min(dm + 1));
    for i in 0..qlen.min(dm + 1) {
        rev_m.push(m[dm - i]);
    }
    let rev_m_inv = vpoly_inv_mod_xk(fp, &rev_m, qlen, ops);
    let mut rev_q = vpoly_mul(fp, &rev_a, &rev_m_inv, ops);
    rev_q.resize(qlen, 0);
    let mut q = vec![0u64; qlen];
    for i in 0..qlen {
        q[dq - i] = rev_q[i];
    }
    vpoly_trim(&mut q);
    let qm = vpoly_mul(fp, &q, m, ops);
    let mut rem = vec![0u64; dm];
    for (i, slot) in rem.iter_mut().enumerate().take(dm) {
        let av = *a.get(i).unwrap_or(&0);
        let qmv = *qm.get(i).unwrap_or(&0);
        *slot = fp.sub(av, qmv, ops);
    }
    vpoly_trim(&mut rem);
    rem
}

// ── Subgroup scalar arithmetic modulo r (u128) ──────────────────────────────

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
    let a = a % r;
    if a == 0 {
        0
    } else {
        r - a
    }
}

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

pub fn gcd_u128(mut a: u128, mut b: u128) -> u128 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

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

// ── Minimal Unsigned & Signed Multi-Precision Integer (CRT / Rational Recon) ─

/// Little-endian base-`2^64` unsigned integer for multi-prime CRT rational reconstruction.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BigUint {
    pub limbs: Vec<u64>,
}

impl BigUint {
    pub fn zero() -> Self {
        Self { limbs: Vec::new() }
    }

    pub fn from_u64(v: u64) -> Self {
        if v == 0 {
            Self::zero()
        } else {
            Self { limbs: vec![v] }
        }
    }

    pub fn is_zero(&self) -> bool {
        self.limbs.is_empty()
    }

    fn trim(&mut self) {
        while self.limbs.last() == Some(&0) {
            self.limbs.pop();
        }
    }

    pub fn bit_len(&self) -> usize {
        match self.limbs.last() {
            None => 0,
            Some(&top) => (self.limbs.len() - 1) * 64 + (64 - top.leading_zeros() as usize),
        }
    }

    pub fn to_u128_checked(&self) -> Option<u128> {
        match self.limbs.len() {
            0 => Some(0),
            1 => Some(self.limbs[0] as u128),
            2 => Some((self.limbs[0] as u128) | ((self.limbs[1] as u128) << 64)),
            _ => None,
        }
    }

    pub fn cmp_val(&self, other: &Self) -> Ordering {
        if self.limbs.len() != other.limbs.len() {
            return self.limbs.len().cmp(&other.limbs.len());
        }
        for i in (0..self.limbs.len()).rev() {
            if self.limbs[i] != other.limbs[i] {
                return self.limbs[i].cmp(&other.limbs[i]);
            }
        }
        Ordering::Equal
    }

    pub fn add_big(&self, other: &Self) -> Self {
        let n = self.limbs.len().max(other.limbs.len());
        let mut out = Vec::with_capacity(n + 1);
        let mut carry = 0u128;
        for i in 0..n {
            let a = *self.limbs.get(i).unwrap_or(&0) as u128;
            let b = *other.limbs.get(i).unwrap_or(&0) as u128;
            let s = a + b + carry;
            out.push(s as u64);
            carry = s >> 64;
        }
        if carry != 0 {
            out.push(carry as u64);
        }
        let mut r = Self { limbs: out };
        r.trim();
        r
    }

    /// Assumes `self >= other`.
    pub fn sub_big(&self, other: &Self) -> Self {
        debug_assert!(self.cmp_val(other) != Ordering::Less);
        let mut out = Vec::with_capacity(self.limbs.len());
        let mut borrow = 0i128;
        for (i, &limb_a) in self.limbs.iter().enumerate() {
            let a = limb_a as i128;
            let b = *other.limbs.get(i).unwrap_or(&0) as i128;
            let mut d = a - b - borrow;
            if d < 0 {
                d += 1i128 << 64;
                borrow = 1;
            } else {
                borrow = 0;
            }
            out.push(d as u64);
        }
        let mut r = Self { limbs: out };
        r.trim();
        r
    }

    pub fn mul_u64(&self, k: u64) -> Self {
        if k == 0 || self.is_zero() {
            return Self::zero();
        }
        let mut out = Vec::with_capacity(self.limbs.len() + 1);
        let mut carry = 0u128;
        let k128 = k as u128;
        for &l in &self.limbs {
            let prod = (l as u128) * k128 + carry;
            out.push(prod as u64);
            carry = prod >> 64;
        }
        if carry != 0 {
            out.push(carry as u64);
        }
        Self { limbs: out }
    }

    pub fn mul_big(&self, other: &Self) -> Self {
        if self.is_zero() || other.is_zero() {
            return Self::zero();
        }
        let mut out = vec![0u64; self.limbs.len() + other.limbs.len()];
        for (i, &ai) in self.limbs.iter().enumerate() {
            let mut carry = 0u128;
            let ai128 = ai as u128;
            for (j, &bj) in other.limbs.iter().enumerate() {
                let acc = (out[i + j] as u128) + ai128 * (bj as u128) + carry;
                out[i + j] = acc as u64;
                carry = acc >> 64;
            }
            let mut pos = i + other.limbs.len();
            while carry != 0 {
                let acc = (out[pos] as u128) + carry;
                out[pos] = acc as u64;
                carry = acc >> 64;
                pos += 1;
            }
        }
        let mut r = Self { limbs: out };
        r.trim();
        r
    }

    pub fn rem_u64(&self, m: u64) -> u64 {
        let mut rem = 0u128;
        let m128 = m as u128;
        for &l in self.limbs.iter().rev() {
            rem = ((rem << 64) | (l as u128)) % m128;
        }
        rem as u64
    }

    pub fn shl1(&mut self) {
        let mut carry = 0u64;
        for l in &mut self.limbs {
            let next_carry = *l >> 63;
            *l = (*l << 1) | carry;
            carry = next_carry;
        }
        if carry != 0 {
            self.limbs.push(carry);
        }
    }

    pub fn set_bit(&mut self, bit: usize) {
        let w = bit / 64;
        let b = bit % 64;
        if w >= self.limbs.len() {
            self.limbs.resize(w + 1, 0);
        }
        self.limbs[w] |= 1u64 << b;
    }

    pub fn get_bit(&self, bit: usize) -> bool {
        let w = bit / 64;
        let b = bit % 64;
        if w >= self.limbs.len() {
            false
        } else {
            ((self.limbs[w] >> b) & 1) == 1
        }
    }

    /// Binary long division returning `(q, r)` with `self = q * rhs + r`, `r < rhs`.
    pub fn div_rem(&self, rhs: &Self) -> (Self, Self) {
        assert!(!rhs.is_zero(), "BigUint division by zero");
        if self.cmp_val(rhs) == Ordering::Less {
            return (Self::zero(), self.clone());
        }
        let mut q = Self::zero();
        let mut r = Self::zero();
        for bit in (0..self.bit_len()).rev() {
            r.shl1();
            if self.get_bit(bit) {
                if r.limbs.is_empty() {
                    r.limbs.push(1);
                } else {
                    r.limbs[0] |= 1;
                }
            }
            if r.cmp_val(rhs) != Ordering::Less {
                r = r.sub_big(rhs);
                q.set_bit(bit);
            }
        }
        q.trim();
        r.trim();
        (q, r)
    }

    /// Integer floor square root via binary search on bits.
    pub fn isqrt(&self) -> Self {
        if self.is_zero() {
            return Self::zero();
        }
        let half_bits = self.bit_len().div_ceil(2);
        let mut res = Self::zero();
        for bit in (0..half_bits).rev() {
            let mut cand = res.clone();
            cand.set_bit(bit);
            if cand.mul_big(&cand).cmp_val(self) != Ordering::Greater {
                res = cand;
            }
        }
        res
    }

    pub fn gcd(mut a: Self, mut b: Self) -> Self {
        while !b.is_zero() {
            let (_, r) = a.div_rem(&b);
            a = b;
            b = r;
        }
        a
    }

    pub fn lcm(&self, other: &Self) -> Self {
        if self.is_zero() || other.is_zero() {
            return Self::zero();
        }
        let g = Self::gcd(self.clone(), other.clone());
        let (q, _) = self.div_rem(&g);
        q.mul_big(other)
    }
}

/// Incremental Chinese Remainder Theorem accumulator over distinct 60-bit primes `q_i`.
#[derive(Clone, Debug)]
pub struct CrtAccumulator {
    pub val: BigUint,
    pub modulus: BigUint,
}

impl CrtAccumulator {
    pub fn new(residue: u64, prime: u64) -> Self {
        Self {
            val: BigUint::from_u64(residue % prime),
            modulus: BigUint::from_u64(prime),
        }
    }

    pub fn push(&mut self, residue: u64, prime: u64) {
        let cur_mod_p = self.val.rem_u64(prime);
        let diff = if residue >= cur_mod_p {
            residue - cur_mod_p
        } else {
            residue + prime - cur_mod_p
        };
        let m_mod_p = self.modulus.rem_u64(prime);
        let m_inv = inv_mod_u64_raw(m_mod_p, prime);
        let k = ((diff as u128 * m_inv as u128) % (prime as u128)) as u64;
        let term = self.modulus.mul_u64(k);
        self.val = self.val.add_big(&term);
        self.modulus = self.modulus.mul_u64(prime);
    }

    /// Wang / Euclidean rational reconstruction of `num / den === val (mod modulus)`
    /// with `|num|, den < sqrt(modulus / 2)`. Returns `Some((abs_num, neg_sign, den))`.
    pub fn rational_reconstruct(&self) -> Option<(BigUint, bool, BigUint)> {
        if self.val.is_zero() {
            return Some((BigUint::zero(), false, BigUint::from_u64(1)));
        }
        let half_m = self.modulus.div_rem(&BigUint::from_u64(2)).0;
        let bound = half_m.isqrt();
        if bound.is_zero() {
            return None;
        }

        let mut r0 = self.modulus.clone();
        let mut r1 = self.val.clone();
        // Track signed t0, t1 as (magnitude, is_neg) with t0 = 0, t1 = 1
        let mut t0 = (BigUint::zero(), false);
        let mut t1 = (BigUint::from_u64(1), false);

        while r1.cmp_val(&bound) == Ordering::Greater {
            if r1.is_zero() {
                return None;
            }
            let (q, rem) = r0.div_rem(&r1);
            r0 = r1;
            r1 = rem;

            // t_next = t0 - q * t1
            let qt1_mag = q.mul_big(&t1.0);
            let qt1_neg = t1.1;
            let t_next = signed_sub(&t0.0, t0.1, &qt1_mag, qt1_neg);
            t0 = t1;
            t1 = t_next;
        }
        if t1.0.is_zero() || t1.0.cmp_val(&bound) == Ordering::Greater {
            return None;
        }
        if BigUint::gcd(r1.clone(), t1.0.clone()) != BigUint::from_u64(1) {
            return None;
        }
        Some((r1, t1.1, t1.0))
    }
}

fn signed_sub(a: &BigUint, a_neg: bool, b: &BigUint, b_neg: bool) -> (BigUint, bool) {
    // Compute a - b = a + (-b)
    let nb_neg = !b_neg;
    if a_neg == nb_neg {
        (a.add_big(b), a_neg)
    } else {
        match a.cmp_val(b) {
            Ordering::Greater | Ordering::Equal => (a.sub_big(b), a_neg),
            Ordering::Less => (b.sub_big(a), nb_neg),
        }
    }
}

/// Zero-`fmul` binary integer Jacobi symbol `(a / n)` for odd `n >= 3`.
/// Returns `0` if `gcd(a, n) > 1`, `+1` if QR, `-1` if NQR.
/// Uses ONLY integer shifts, subtractions, and bit tests (zero field multiplications!).
#[inline]
pub fn jacobi_symbol_u64(mut a: u64, mut n: u64) -> i8 {
    debug_assert!(n >= 3 && (n & 1) == 1);
    a %= n;
    if a == 0 {
        return 0;
    }
    let mut t: i8 = 1;
    while a != 0 {
        let tz = a.trailing_zeros();
        a >>= tz;
        if (tz & 1) == 1 {
            let n8 = n & 7;
            if n8 == 3 || n8 == 5 {
                t = -t;
            }
        }
        std::mem::swap(&mut a, &mut n);
        if (a & 3) == 3 && (n & 3) == 3 {
            t = -t;
        }
        a %= n;
    }
    if n == 1 {
        t
    } else {
        0
    }
}

/// Fixed-width 256-bit unsigned accumulator (`[lo: u128, hi: u128]`) for CSR row-wise
/// delayed modular reduction in `b = 8` Block Wiedemann (`reduce` ONCE per row/lane!).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct U256Acc {
    pub lo: u128,
    pub hi: u128,
}

impl U256Acc {
    pub const ZERO: Self = Self { lo: 0, hi: 0 };

    #[inline]
    pub fn add_u128(&mut self, v: u128) {
        let (nlo, carry) = self.lo.overflowing_add(v);
        self.lo = nlo;
        if carry {
            self.hi += 1;
        }
    }

    /// Accumulate exact 256-bit product `a * b` without modular reduction.
    #[inline]
    pub fn add_mul_u128(&mut self, a: u128, b: u128) {
        let a_lo = a as u64 as u128;
        let a_hi = a >> 64;
        let b_lo = b as u64 as u128;
        let b_hi = b >> 64;

        let p0 = a_lo * b_lo;
        let p1 = a_lo * b_hi;
        let p2 = a_hi * b_lo;
        let p3 = a_hi * b_hi;

        let mid = (p0 >> 64) + (p1 as u64 as u128) + (p2 as u64 as u128);
        let prod_lo = (p0 & 0xFFFF_FFFF_FFFF_FFFF) | (mid << 64);
        let prod_hi = p3 + (p1 >> 64) + (p2 >> 64) + (mid >> 64);

        let (nlo, c1) = self.lo.overflowing_add(prod_lo);
        self.lo = nlo;
        self.hi = self.hi.wrapping_add(prod_hi).wrapping_add(c1 as u128);
    }

    /// Single deferred reduction `self mod r` (exact for any `r > 0`).
    #[inline]
    pub fn reduce_mod(&self, r: u128) -> u128 {
        if self.hi == 0 {
            return self.lo % r;
        }
        // Reduce `(hi * 2^128 + lo) mod r` using 4x32-bit Horner shifts (zero overflow for r < 2^96,
        // and safe for any r < 2^127 via bit-shift):
        let mut rem = self.hi % r;
        if r < (1u128 << 95) {
            for _ in 0..4 {
                rem = (rem << 32) % r;
            }
        } else {
            for _ in 0..128 {
                rem = add_mod_u128(rem, rem, r);
            }
        }
        add_mod_u128(rem, self.lo % r, r)
    }
}
