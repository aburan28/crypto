//! Prime-field arithmetic, exact `OpCount` (`FPM = fmul + fsqr + 10 * finv`),
//! zero-`fmul` binary Euclidean Jacobi symbol (`R4-L1a` Pellet-Stickelberger oracle),
//! Montgomery batch inversion, quadratic residue tables, Tonelli-Shanks,
//! multi-prime `U1024` CRT rational reconstruction, and deterministic PRNG utilities.

use std::ops::{Add, AddAssign, Sub};

/// Exact field-operation counter with `FPM = fmul + fsqr + 10 * finv`.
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

impl Sub for OpCount {
    type Output = Self;

    #[inline]
    fn sub(self, rhs: Self) -> Self::Output {
        Self {
            fmul: self.fmul.saturating_sub(rhs.fmul),
            fsqr: self.fsqr.saturating_sub(rhs.fsqr),
            fadd: self.fadd.saturating_sub(rhs.fadd),
            finv: self.finv.saturating_sub(rhs.finv),
        }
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
    debug_assert_eq!(r0, 1);
    t0.rem_euclid(p as i128) as u64
}

/// Zero-`fmul` binary Euclidean Jacobi symbol `(a / n)` for odd `n >= 3` (`0 fmul, 0 fsqr, 0 finv`).
/// Charges 1 `fadd` per Euclidean reduction step for conservative integer accounting.
#[inline]
pub fn jacobi_symbol_u64(mut a: u64, mut n: u64, ops: &mut OpCount) -> i8 {
    debug_assert!(n >= 3 && (n & 1) == 1);
    a %= n;
    if a == 0 {
        return 0;
    }
    let mut sign: i8 = 1;
    while a != 0 {
        let tz = a.trailing_zeros();
        if (tz & 1) == 1 {
            let r8 = n & 7;
            if r8 == 3 || r8 == 5 {
                sign = -sign;
            }
        }
        a >>= tz;
        if a == 1 {
            return sign;
        }
        if (a & 3) == 3 && (n & 3) == 3 {
            sign = -sign;
        }
        std::mem::swap(&mut a, &mut n);
        a %= n;
        ops.fadd += 1;
    }
    if n == 1 {
        sign
    } else {
        0
    }
}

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

/// Montgomery batch inversion over `F_p`: `1 finv + 3*(k - 1) fmul` for `k` non-zero elements.
pub fn batch_inv(p: u64, vals: &[u64], out: &mut [u64], ops: &mut OpCount) {
    assert_eq!(vals.len(), out.len());
    let n = vals.len();
    if n == 0 {
        return;
    }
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
            let vi = vals[i];
            out[i] = fmul(p, inv_acc, out[i - 1], ops);
            inv_acc = fmul(p, inv_acc, vi, ops);
        }
        out[0] = inv_acc;
        return;
    }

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

/// Precomputed quadratic character `chi` and canonical square-root table `sqrt_tab`.
#[derive(Clone, Debug)]
pub struct FieldTables {
    pub p: u64,
    pub inv2: u64,
    pub chi: Vec<i8>,
    pub sqrt_tab: Vec<u32>,
}

impl FieldTables {
    pub fn new_counted(p: u64, ops: &mut OpCount) -> Self {
        assert!(p >= 5 && (p & 1) == 1);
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

    pub fn new_uncounted(p: u64) -> Self {
        let mut dummy = OpCount::ZERO;
        Self::new_counted(p, &mut dummy)
    }
}

/// Space-`O(1)` counted Tonelli-Shanks square-root oracle over `F_p`.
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
        assert!(p >= 5 && (p & 1) == 1);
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

/// Fixed-width unsigned `(64 * W)`-bit integer (`W` little-endian `u64` limbs) for Unimodular-SGE
/// Order-Free Multi-Prime CRT Euclidean rational reconstruction up to `>30`-bit `r` (`p = 32771`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct BigUint<const W: usize>(pub [u64; W]);

pub type U1024 = BigUint<16>;
pub type U2048 = BigUint<32>;

impl<const W: usize> PartialOrd for BigUint<W> {
    #[inline]
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(other))
    }
}

impl<const W: usize> Ord for BigUint<W> {
    #[inline]
    fn cmp(&self, other: &Self) -> std::cmp::Ordering {
        for i in (0..W).rev() {
            match self.0[i].cmp(&other.0[i]) {
                std::cmp::Ordering::Equal => continue,
                ord => return ord,
            }
        }
        std::cmp::Ordering::Equal
    }
}

impl<const W: usize> BigUint<W> {
    pub const ZERO: Self = Self([0; W]);

    #[inline]
    pub const fn one() -> Self {
        Self::from_u64(1)
    }

    #[inline]
    pub const fn from_u64(v: u64) -> Self {
        let mut limbs = [0u64; W];
        limbs[0] = v;
        Self(limbs)
    }

    #[inline]
    pub fn pow2(bit: usize) -> Self {
        assert!(bit < W * 64);
        let mut out = [0u64; W];
        out[bit / 64] = 1u64 << (bit % 64);
        Self(out)
    }

    #[inline]
    pub fn is_zero(&self) -> bool {
        self.0 == [0; W]
    }

    #[inline]
    pub fn to_u64_opt(&self) -> Option<u64> {
        if self.0[1..W].iter().all(|&w| w == 0) {
            Some(self.0[0])
        } else {
            None
        }
    }

    #[inline]
    pub fn bit_len(&self) -> usize {
        for i in (0..W).rev() {
            if self.0[i] != 0 {
                return i * 64 + (64 - self.0[i].leading_zeros() as usize);
            }
        }
        0
    }

    #[inline]
    pub fn get_bit(&self, bit: usize) -> bool {
        ((self.0[bit / 64] >> (bit % 64)) & 1) == 1
    }

    #[inline]
    pub fn set_bit(&mut self, bit: usize) {
        self.0[bit / 64] |= 1u64 << (bit % 64);
    }

    #[inline]
    pub fn shl1_with_bit(&self, bit0: bool) -> Option<Self> {
        if (self.0[W - 1] >> 63) != 0 {
            return None;
        }
        let mut out = [0u64; W];
        let mut carry = u64::from(bit0);
        for (slot, &w) in out.iter_mut().zip(self.0.iter()) {
            *slot = (w << 1) | carry;
            carry = w >> 63;
        }
        Some(Self(out))
    }

    #[inline]
    pub fn add_checked(&self, rhs: &Self) -> Option<Self> {
        let mut out = [0u64; W];
        let mut carry = 0u128;
        for (i, slot) in out.iter_mut().enumerate() {
            let s = (self.0[i] as u128) + (rhs.0[i] as u128) + carry;
            *slot = s as u64;
            carry = s >> 64;
        }
        if carry == 0 {
            Some(Self(out))
        } else {
            None
        }
    }

    #[inline]
    pub fn sub(&self, rhs: &Self) -> Self {
        debug_assert!(self >= rhs);
        let mut out = [0u64; W];
        let mut borrow = 0i128;
        for (i, slot) in out.iter_mut().enumerate() {
            let d = (self.0[i] as i128) - (rhs.0[i] as i128) - borrow;
            if d < 0 {
                *slot = (d + (1i128 << 64)) as u64;
                borrow = 1;
            } else {
                *slot = d as u64;
                borrow = 0;
            }
        }
        Self(out)
    }

    #[inline]
    pub fn mul_u64_checked(&self, k: u64) -> Option<Self> {
        let mut out = [0u64; W];
        let mut carry = 0u128;
        for (i, slot) in out.iter_mut().enumerate() {
            let p = (self.0[i] as u128) * (k as u128) + carry;
            *slot = p as u64;
            carry = p >> 64;
        }
        if carry == 0 {
            Some(Self(out))
        } else {
            None
        }
    }

    pub fn mul_checked(&self, rhs: &Self) -> Option<Self> {
        let mut acc = [0u64; W];
        for i in 0..W {
            if self.0[i] == 0 {
                continue;
            }
            let mut carry = 0u128;
            for j in 0..W {
                let prod = (self.0[i] as u128) * (rhs.0[j] as u128);
                if i + j < W {
                    let s = (acc[i + j] as u128) + prod + carry;
                    acc[i + j] = s as u64;
                    carry = s >> 64;
                } else if prod != 0 || carry != 0 {
                    return None;
                }
            }
            if carry != 0 {
                return None;
            }
        }
        Some(Self(acc))
    }

    #[inline]
    pub fn rem_u64(&self, m: u64) -> u64 {
        let mut rem = 0u128;
        for i in (0..W).rev() {
            rem = ((rem << 64) | (self.0[i] as u128)) % (m as u128);
        }
        rem as u64
    }

    pub fn div_rem(&self, d: &Self) -> (Self, Self) {
        assert!(!d.is_zero());
        if self < d {
            return (Self::ZERO, *self);
        }
        let mut q = Self::ZERO;
        let mut r = Self::ZERO;
        for bit in (0..self.bit_len()).rev() {
            r = r
                .shl1_with_bit(self.get_bit(bit))
                .expect("remainder shift fits BigUint");
            if &r >= d {
                r = r.sub(d);
                q.set_bit(bit);
            }
        }
        (q, r)
    }
}

impl U1024 {
    pub const ONE: Self = Self::from_u64(1);
}

impl U2048 {
    pub const ONE: Self = Self::from_u64(1);
}

pub fn gcd_biguint<const W: usize>(mut a: BigUint<W>, mut b: BigUint<W>) -> BigUint<W> {
    while !b.is_zero() {
        let (_, r) = a.div_rem(&b);
        a = b;
        b = r;
    }
    a
}

pub fn gcd_u1024(a: U1024, b: U1024) -> U1024 {
    gcd_biguint(a, b)
}

/// Generate `count` distinct deterministic 30-bit primes `>= 1_000_000_007`.
pub fn deterministic_30bit_crt_primes(count: usize) -> Vec<u64> {
    let mut out = Vec::with_capacity(count);
    let mut cand = 1_000_000_007u64;
    while out.len() < count {
        if is_prime_u64(cand) {
            out.push(cand);
        }
        cand += 2;
    }
    out
}

/// Multi-prime CRT + unsigned alternating-sign Euclidean rational reconstruction in `BigUint<W>`.
pub fn crt_and_rational_reconstruct_biguint<const W: usize>(
    residues: &[u64],
    moduli: &[u64],
    den_bound: &BigUint<W>,
    ops: &mut OpCount,
) -> Option<(bool, BigUint<W>, BigUint<W>)> {
    assert_eq!(residues.len(), moduli.len());
    if moduli.is_empty() {
        return None;
    }
    let mut m_prod = BigUint::<W>::from_u64(moduli[0]);
    let mut x_acc = BigUint::<W>::from_u64(residues[0] % moduli[0]);
    for i in 1..moduli.len() {
        let qi = moduli[i];
        let ri = residues[i] % qi;
        let m_mod_q = m_prod.rem_u64(qi);
        let inv_m = finv(qi, m_mod_q, ops);
        let x_mod_q = x_acc.rem_u64(qi);
        let diff = fsub(qi, ri, x_mod_q, ops);
        let k = fmul(qi, diff, inv_m, ops);
        let mk = m_prod.mul_u64_checked(k)?;
        x_acc = x_acc.add_checked(&mk)?;
        m_prod = m_prod.mul_u64_checked(qi)?;
    }

    let mut r0 = m_prod;
    let mut r1 = x_acc;
    let mut t0 = BigUint::<W>::ZERO;
    let mut t1 = BigUint::<W>::one();
    let mut t1_neg = false;

    while &r1 > den_bound {
        if r1.is_zero() {
            break;
        }
        let (q, nr) = r0.div_rem(&r1);
        ops.fmul += 8;
        ops.fadd += 8;
        let qt1 = q.mul_checked(&t1)?;
        let nt = t0.add_checked(&qt1)?;
        r0 = r1;
        r1 = nr;
        t0 = t1;
        t1 = nt;
        t1_neg = !t1_neg;
    }

    if t1.is_zero() || &t1 > den_bound {
        return None;
    }
    let g = gcd_biguint(r1, t1);
    let (abs_num, _) = r1.div_rem(&g);
    let (den, _) = t1.div_rem(&g);
    if den.is_zero() {
        return None;
    }
    Some((t1_neg && !abs_num.is_zero(), abs_num, den))
}

/// Multi-prime CRT + Euclidean rational reconstruction in `U1024`.
pub fn crt_and_rational_reconstruct_u1024(
    residues: &[u64],
    moduli: &[u64],
    den_bound: &U1024,
    ops: &mut OpCount,
) -> Option<(bool, U1024, U1024)> {
    crt_and_rational_reconstruct_biguint::<16>(residues, moduli, den_bound, ops)
}

/// OLS log-log empirical scaling exponent fit `ln(FPM) = alpha + beta * ln(x)` with `R^2` and 95% CI.
#[derive(Clone, Copy, Debug, Default)]
pub struct OlsLogLogFit {
    pub n_points: usize,
    pub beta: f64,
    pub alpha: f64,
    pub r_squared: f64,
    pub se_beta: f64,
    pub ci95_low: f64,
    pub ci95_high: f64,
}

/// Exact two-sided Student-t critical value `t_{0.975, df}` for 95% CI (`df = n - 2`).
#[inline]
fn student_t_975(df: usize) -> f64 {
    match df {
        1 => 12.706_205,
        2 => 4.302_653,
        3 => 3.182_446,
        4 => 2.776_445,
        5 => 2.570_582,
        6 => 2.446_912,
        7 => 2.364_624,
        8 => 2.306_004,
        9 => 2.262_157,
        10 => 2.228_139,
        _ => 1.959_964,
    }
}

/// Compute exact OLS log-log slope `beta` (`FPM ~ exp(alpha) * x^beta`), `R^2`, and 95% CI.
pub fn ols_log_log_exponent(xs: &[f64], ys: &[f64]) -> OlsLogLogFit {
    let n = xs.len().min(ys.len());
    assert!(n >= 3, "OLS log-log fit requires >= 3 points");
    let lxs: Vec<f64> = xs[..n].iter().map(|&v| v.ln()).collect();
    let lys: Vec<f64> = ys[..n].iter().map(|&v| v.ln()).collect();
    let x_bar = lxs.iter().sum::<f64>() / (n as f64);
    let y_bar = lys.iter().sum::<f64>() / (n as f64);

    let mut s_xx = 0.0f64;
    let mut s_xy = 0.0f64;
    let mut s_yy = 0.0f64;
    for i in 0..n {
        let dx = lxs[i] - x_bar;
        let dy = lys[i] - y_bar;
        s_xx += dx * dx;
        s_xy += dx * dy;
        s_yy += dy * dy;
    }
    let beta = s_xy / s_xx;
    let alpha = y_bar - beta * x_bar;

    let mut sse = 0.0f64;
    for i in 0..n {
        let resid = lys[i] - (alpha + beta * lxs[i]);
        sse += resid * resid;
    }
    let r_squared = if s_yy > 0.0 { 1.0 - sse / s_yy } else { 1.0 };
    let df = n - 2;
    let se_beta = (sse / ((df as f64) * s_xx)).max(0.0).sqrt();
    let half_w = student_t_975(df) * se_beta;

    OlsLogLogFit {
        n_points: n,
        beta,
        alpha,
        r_squared,
        se_beta,
        ci95_low: beta - half_w,
        ci95_high: beta + half_w,
    }
}
