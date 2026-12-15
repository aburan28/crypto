//! Exact prime-field arithmetic over `F_p`, `u128`/`U256` delayed-reduction scalar ring `Z/rZ`,
//! arbitrary-precision `BigUint` for Multi-Prime CRT `Z`-relation-lattice determinants, zero-`fmul`
//! integer Jacobi symbol `(a | p)`, deterministic `Rng64`, and operation counters
//! (`fmul`, `fsqr`, `fadd`, `finv`, `jops`, `FPM = fmul + fsqr + 10*finv`).

use std::cmp::Ordering;
use std::ops::{Add, AddAssign};

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct OpCounter {
    pub fmul: u64,
    pub fsqr: u64,
    pub fadd: u64,
    pub finv: u64,
    /// Counted Jacobian group operations (`Curve4::add` and `Curve4::double`).
    pub jops: u64,
}

impl OpCounter {
    #[inline]
    pub const fn fpm(&self) -> u64 {
        self.fmul + self.fsqr + 10 * self.finv
    }

    #[inline]
    pub const fn fpm_unit_inv(&self) -> u64 {
        self.fmul + self.fsqr + self.finv
    }
}

impl Add for OpCounter {
    type Output = OpCounter;
    #[inline]
    fn add(self, rhs: OpCounter) -> OpCounter {
        OpCounter {
            fmul: self.fmul + rhs.fmul,
            fsqr: self.fsqr + rhs.fsqr,
            fadd: self.fadd + rhs.fadd,
            finv: self.finv + rhs.finv,
            jops: self.jops + rhs.jops,
        }
    }
}

impl AddAssign for OpCounter {
    #[inline]
    fn add_assign(&mut self, rhs: OpCounter) {
        self.fmul += rhs.fmul;
        self.fsqr += rhs.fsqr;
        self.fadd += rhs.fadd;
        self.finv += rhs.finv;
        self.jops += rhs.jops;
    }
}

/// Deterministic `SplitMix64` PRNG.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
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
        mix64(self.state)
    }

    #[inline]
    pub fn next_u128(&mut self) -> u128 {
        (u128::from(self.next_u64()) << 64) | u128::from(self.next_u64())
    }

    #[inline]
    pub fn gen_range_u64(&mut self, bound: u64) -> u64 {
        assert!(bound > 0);
        self.next_u64() % bound
    }

    #[inline]
    pub fn gen_range_u128(&mut self, bound: u128) -> u128 {
        assert!(bound > 0);
        self.next_u128() % bound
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
    for small in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == small {
            return true;
        }
        if n.is_multiple_of(small) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while d.is_multiple_of(2) {
        d >>= 1;
        s += 1;
    }
    for witness in [2u64, 325, 9375, 28178, 450775, 9780504, 1795265022] {
        let a = witness % n;
        if a == 0 {
            continue;
        }
        let mut x = pow_mod_uncounted_u64(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut comp = true;
        for _ in 1..s {
            x = ((u128::from(x) * u128::from(x)) % u128::from(n)) as u64;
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

pub fn is_prime_u128(n: u128) -> bool {
    if n <= u128::from(u64::MAX) {
        return is_prime_u64(n as u64);
    }
    for small in [2u128, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47] {
        if n == small {
            return true;
        }
        if n.is_multiple_of(small) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while d.is_multiple_of(2) {
        d >>= 1;
        s += 1;
    }
    for witness in [2u128, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        let a = witness % n;
        if a == 0 {
            continue;
        }
        let mut x = mod_pow_u128_uncounted(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut comp = true;
        for _ in 1..s {
            x = mul_mod_u128_uncounted(x, x, n);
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
pub fn pow_mod_uncounted_u64(mut base: u64, mut exp: u64, m: u64) -> u64 {
    let mut res = 1u64 % m;
    base %= m;
    while exp > 0 {
        if exp & 1 == 1 {
            res = ((u128::from(res) * u128::from(base)) % u128::from(m)) as u64;
        }
        exp >>= 1;
        if exp > 0 {
            base = ((u128::from(base) * u128::from(base)) % u128::from(m)) as u64;
        }
    }
    res
}

#[inline]
pub fn mul_mod_u128_uncounted(mut a: u128, mut b: u128, m: u128) -> u128 {
    a %= m;
    b %= m;
    if a <= u128::from(u64::MAX) && b <= u128::from(u64::MAX) {
        return (a * b) % m;
    }
    let mut res = 0u128;
    while b > 0 {
        if b & 1 == 1 {
            res = if res >= m - a { res - (m - a) } else { res + a };
        }
        b >>= 1;
        if b > 0 {
            a = if a >= m - a { a - (m - a) } else { a + a };
        }
    }
    res
}

#[inline]
pub fn mod_pow_u128_uncounted(mut base: u128, mut exp: u128, m: u128) -> u128 {
    let mut res = 1u128 % m;
    base %= m;
    while exp > 0 {
        if exp & 1 == 1 {
            res = mul_mod_u128_uncounted(res, base, m);
        }
        exp >>= 1;
        if exp > 0 {
            base = mul_mod_u128_uncounted(base, base, m);
        }
    }
    res
}

pub fn inv_mod_u64(a: u64, m: u64) -> Option<u64> {
    if m == 0 {
        return None;
    }
    let (mut r0, mut r1) = (m as i128, (a % m) as i128);
    let (mut t0, mut t1) = (0i128, 1i128);
    while r1 != 0 {
        let q = r0 / r1;
        (r0, r1) = (r1, r0 - q * r1);
        (t0, t1) = (t1, t0 - q * t1);
    }
    if r0 != 1 {
        None
    } else {
        Some(t0.rem_euclid(m as i128) as u64)
    }
}

/// Prime field `F_p` (`5 < p < 2^31`) with exact counted operations.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Fp {
    pub p: u64,
    pub inv2: u64,
    pub inv3: u64,
    pub inv4: u64,
}

impl Fp {
    pub fn new(p: u64) -> Self {
        assert!(p > 5 && p < (1u64 << 31) && is_prime_u64(p));
        Self {
            p,
            inv2: p.div_ceil(2),
            inv3: pow_mod_uncounted_u64(3, p - 2, p),
            inv4: pow_mod_uncounted_u64(4, p - 2, p),
        }
    }

    #[inline]
    pub fn add(&self, a: u64, b: u64, ops: &mut OpCounter) -> u64 {
        ops.fadd += 1;
        let s = a + b;
        if s >= self.p {
            s - self.p
        } else {
            s
        }
    }

    #[inline]
    pub fn sub(&self, a: u64, b: u64, ops: &mut OpCounter) -> u64 {
        ops.fadd += 1;
        if a >= b {
            a - b
        } else {
            a + self.p - b
        }
    }

    #[inline]
    pub fn neg(&self, a: u64, ops: &mut OpCounter) -> u64 {
        if a == 0 {
            0
        } else {
            ops.fadd += 1;
            self.p - a
        }
    }

    #[inline]
    pub fn dbl(&self, a: u64, ops: &mut OpCounter) -> u64 {
        self.add(a, a, ops)
    }

    #[inline]
    pub fn mul(&self, a: u64, b: u64, ops: &mut OpCounter) -> u64 {
        ops.fmul += 1;
        ((u128::from(a) * u128::from(b)) % u128::from(self.p)) as u64
    }

    #[inline]
    pub fn sqr(&self, a: u64, ops: &mut OpCounter) -> u64 {
        ops.fsqr += 1;
        ((u128::from(a) * u128::from(a)) % u128::from(self.p)) as u64
    }

    #[inline]
    pub fn inv(&self, a: u64, ops: &mut OpCounter) -> u64 {
        debug_assert!(a != 0 && a < self.p);
        ops.finv += 1;
        let (mut r0, mut r1) = (self.p as i64, a as i64);
        let (mut t0, mut t1) = (0i64, 1i64);
        while r1 != 0 {
            let q = r0 / r1;
            (r0, r1) = (r1, r0 - q * r1);
            (t0, t1) = (t1, t0 - q * t1);
        }
        debug_assert_eq!(r0, 1);
        t0.rem_euclid(self.p as i64) as u64
    }

    pub fn batch_inv(&self, vals: &[u64], out: &mut [u64], ops: &mut OpCounter) {
        let k = vals.len();
        assert_eq!(out.len(), k);
        if k == 0 {
            return;
        }
        if k == 1 {
            out[0] = self.inv(vals[0], ops);
            return;
        }
        let mut pref = vec![0u64; k];
        pref[0] = vals[0];
        for i in 1..k {
            pref[i] = self.mul(pref[i - 1], vals[i], ops);
        }
        let mut inv_acc = self.inv(pref[k - 1], ops);
        for i in (1..k).rev() {
            out[i] = self.mul(inv_acc, pref[i - 1], ops);
            inv_acc = self.mul(inv_acc, vals[i], ops);
        }
        out[0] = inv_acc;
    }

    #[inline]
    pub fn pow(&self, mut base: u64, mut exp: u64, ops: &mut OpCounter) -> u64 {
        let mut res = 1u64;
        base %= self.p;
        while exp > 0 {
            if exp & 1 == 1 {
                res = self.mul(res, base, ops);
            }
            exp >>= 1;
            if exp > 0 {
                base = self.sqr(base, ops);
            }
        }
        res
    }
}

#[derive(Clone, Copy, Debug)]
pub struct FpCubeRootData {
    pub omega: u64,
    pub omega2: u64,
    pub inv_3_sqrt_neg3: u64,
    pub s: u32,
    pub q: u64,
    pub q_mod3: u64,
    pub exp_init: u64,
    pub g3: u64,
}

#[derive(Clone, Copy, Debug)]
pub struct TorusCubeRootData {
    pub m: u64,
    pub lucas_inv3: Option<u64>,
    pub s: u32,
    pub q: u64,
    pub q_mod3: u64,
    pub exp_init: u64,
    pub g3: (u64, u64),
    pub omega: (u64, u64),
}

#[derive(Clone, Debug)]
pub struct FieldTables {
    pub fp: Fp,
    pub chi: Vec<i8>,
    pub sqrt: Vec<u32>,
    pub cbrt_fp: Option<FpCubeRootData>,
    pub cbrt_torus: Option<TorusCubeRootData>,
}

impl FieldTables {
    pub fn build(p: u64, setup_ops: &mut OpCounter) -> Self {
        let fp = Fp::new(p);
        let n = p as usize;
        let mut chi = vec![-1i8; n];
        let mut sqrt = vec![u32::MAX; n];
        chi[0] = 0;
        sqrt[0] = 0;
        for y in 1..=((p - 1) / 2) {
            let sq = fp.sqr(y, setup_ops) as usize;
            chi[sq] = 1;
            sqrt[sq] = y as u32;
        }

        let (cbrt_fp, cbrt_torus) = if p % 3 == 1 {
            let neg3 = fp.sub(0, 3 % p, setup_ops);
            let sqrt_neg3 = u64::from(sqrt[neg3 as usize]);
            let omega = fp.mul(fp.sub(sqrt_neg3, 1, setup_ops), fp.inv2, setup_ops);
            let omega2 = fp.sqr(omega, setup_ops);
            let inv_3_sqrt_neg3 = fp.inv(fp.mul(3 % p, sqrt_neg3, setup_ops), setup_ops);
            let mut q = p - 1;
            let mut s = 0u32;
            while q.is_multiple_of(3) {
                q /= 3;
                s += 1;
            }
            let q_mod3 = q % 3;
            let exp_init = if q_mod3 == 1 {
                (2 * q + 1) / 3
            } else {
                (q + 1) / 3
            };
            let mut z = 2u64;
            while fp.pow(z, (p - 1) / 3, setup_ops) == 1 {
                z += 1;
            }
            let g3 = fp.pow(z, q, setup_ops);
            (
                Some(FpCubeRootData {
                    omega,
                    omega2,
                    inv_3_sqrt_neg3,
                    s,
                    q,
                    q_mod3,
                    exp_init,
                    g3,
                }),
                None,
            )
        } else {
            let m = (p + 1) / 3;
            let mut q = p + 1;
            let mut s = 0u32;
            while q.is_multiple_of(3) {
                q /= 3;
                s += 1;
            }
            let lucas_inv3 = if s == 1 { inv_mod_u64(3, m) } else { None };
            let q_mod3 = q % 3;
            let exp_init = if q_mod3 == 1 {
                (2 * q + 1) / 3
            } else {
                (q + 1) / 3
            };
            let omega = (fp.sub(0, fp.inv2, setup_ops), fp.inv2);
            let mut g3 = (1u64, 0u64);
            let check_exp = (p + 1) / 3;
            for c in 1..p {
                let den = fp.add(fp.sqr(c, setup_ops), 3 % p, setup_ops);
                let inv_den = fp.inv(den, setup_ops);
                let re = fp.mul(
                    fp.sub(fp.sqr(c, setup_ops), 3 % p, setup_ops),
                    inv_den,
                    setup_ops,
                );
                let im = fp.mul(fp.dbl(c, setup_ops), inv_den, setup_ops);
                let u = (re, im);
                if torus_pow(&fp, u, check_exp, setup_ops) != (1, 0) {
                    g3 = torus_pow(&fp, u, q, setup_ops);
                    break;
                }
            }
            (
                None,
                Some(TorusCubeRootData {
                    m,
                    lucas_inv3,
                    s,
                    q,
                    q_mod3,
                    exp_init,
                    g3,
                    omega,
                }),
            )
        };

        Self {
            fp,
            chi,
            sqrt,
            cbrt_fp,
            cbrt_torus,
        }
    }

    pub fn cbrt_in_fp(&self, a: u64, ops: &mut OpCounter) -> Option<u64> {
        let data = self.cbrt_fp?;
        if a == 0 {
            return Some(0);
        }
        let fp = &self.fp;
        let b = fp.pow(a, data.q, ops);
        let mut check = b;
        for _ in 1..data.s {
            let sq = fp.sqr(check, ops);
            check = fp.mul(sq, check, ops);
        }
        if check != 1 {
            return None;
        }
        let mut x = fp.pow(a, data.exp_init, ops);
        let mut t = if data.q_mod3 == 1 { fp.sqr(b, ops) } else { b };
        let mut h = data.g3;
        let mut cur_s = data.s;
        while t != 1 {
            let mut i = 0u32;
            let mut tt = t;
            while tt != 1 {
                let sq = fp.sqr(tt, ops);
                tt = fp.mul(sq, tt, ops);
                i += 1;
            }
            let mut h_step = h;
            for _ in 0..(cur_s - i - 1) {
                let sq = fp.sqr(h_step, ops);
                h_step = fp.mul(sq, h_step, ops);
            }
            let h_cube = {
                let sq = fp.sqr(h_step, ops);
                fp.mul(sq, h_step, ops)
            };
            let t1 = fp.mul(t, h_cube, ops);
            let mut chk = t1;
            for _ in 0..(i - 1) {
                let sq = fp.sqr(chk, ops);
                chk = fp.mul(sq, chk, ops);
            }
            if chk == 1 {
                t = t1;
                x = fp.mul(x, h_step, ops);
            } else {
                t = fp.mul(t1, h_cube, ops);
                let h_step2 = fp.sqr(h_step, ops);
                x = fp.mul(x, h_step2, ops);
            }
            h = h_cube;
            cur_s = i;
        }
        Some(x)
    }

    pub fn lucas_v(&self, t: u64, e: u64, ops: &mut OpCounter) -> u64 {
        let fp = &self.fp;
        if e == 0 {
            return 2;
        }
        if e == 1 {
            return t;
        }
        let mut v0 = 2u64;
        let mut v1 = t;
        let bits = 64 - e.leading_zeros();
        for bit in (0..bits).rev() {
            if (e >> bit) & 1 == 0 {
                let next_v1 = fp.sub(fp.mul(v0, v1, ops), t, ops);
                let next_v0 = fp.sub(fp.sqr(v0, ops), 2, ops);
                v0 = next_v0;
                v1 = next_v1;
            } else {
                let next_v0 = fp.sub(fp.mul(v0, v1, ops), t, ops);
                let next_v1 = fp.sub(fp.sqr(v1, ops), 2, ops);
                v0 = next_v0;
                v1 = next_v1;
            }
        }
        v0
    }

    pub fn cbrt_in_torus(&self, u: (u64, u64), ops: &mut OpCounter) -> Option<(u64, u64)> {
        let data = self.cbrt_torus?;
        let fp = &self.fp;
        let b = torus_pow(fp, u, data.q, ops);
        let mut check = b;
        for _ in 1..data.s {
            check = torus_cube(fp, check, ops);
        }
        if check != (1, 0) {
            return None;
        }
        let mut x = torus_pow(fp, u, data.exp_init, ops);
        let mut t = if data.q_mod3 == 1 {
            torus_sqr(fp, b, ops)
        } else {
            b
        };
        let mut h = data.g3;
        let mut cur_s = data.s;
        while t != (1, 0) {
            let mut i = 0u32;
            let mut tt = t;
            while tt != (1, 0) {
                tt = torus_cube(fp, tt, ops);
                i += 1;
            }
            let mut h_step = h;
            for _ in 0..(cur_s - i - 1) {
                h_step = torus_cube(fp, h_step, ops);
            }
            let h_cube = torus_cube(fp, h_step, ops);
            let t1 = torus_mul(fp, t, h_cube, ops);
            let mut chk = t1;
            for _ in 0..(i - 1) {
                chk = torus_cube(fp, chk, ops);
            }
            if chk == (1, 0) {
                t = t1;
                x = torus_mul(fp, x, h_step, ops);
            } else {
                t = torus_mul(fp, t1, h_cube, ops);
                let h_step2 = torus_sqr(fp, h_step, ops);
                x = torus_mul(fp, x, h_step2, ops);
            }
            h = h_cube;
            cur_s = i;
        }
        Some(x)
    }
}

#[inline]
pub fn torus_mul(fp: &Fp, a: (u64, u64), b: (u64, u64), ops: &mut OpCounter) -> (u64, u64) {
    let t0 = fp.mul(a.0, b.0, ops);
    let t1 = fp.mul(a.1, b.1, ops);
    let three_t1 = fp.add(fp.dbl(t1, ops), t1, ops);
    let re = fp.sub(t0, three_t1, ops);
    let s = fp.mul(fp.add(a.0, a.1, ops), fp.add(b.0, b.1, ops), ops);
    let im = fp.sub(fp.sub(s, t0, ops), t1, ops);
    (re, im)
}

#[inline]
pub fn torus_sqr(fp: &Fp, a: (u64, u64), ops: &mut OpCounter) -> (u64, u64) {
    let a0_2 = fp.sqr(a.0, ops);
    let a1_2 = fp.sqr(a.1, ops);
    let three_a1_2 = fp.add(fp.dbl(a1_2, ops), a1_2, ops);
    let re = fp.sub(a0_2, three_a1_2, ops);
    let im = fp.dbl(fp.mul(a.0, a.1, ops), ops);
    (re, im)
}

#[inline]
pub fn torus_cube(fp: &Fp, a: (u64, u64), ops: &mut OpCounter) -> (u64, u64) {
    let sq = torus_sqr(fp, a, ops);
    torus_mul(fp, sq, a, ops)
}

pub fn torus_pow(fp: &Fp, mut base: (u64, u64), mut exp: u64, ops: &mut OpCounter) -> (u64, u64) {
    let mut res = (1u64, 0u64);
    while exp > 0 {
        if exp & 1 == 1 {
            res = torus_mul(fp, res, base, ops);
        }
        exp >>= 1;
        if exp > 0 {
            base = torus_sqr(fp, base, ops);
        }
    }
    res
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ModR {
    pub r: u128,
}

impl ModR {
    #[inline]
    pub const fn new(r: u128) -> Self {
        assert!(r > 2);
        Self { r }
    }

    #[inline]
    pub fn add(&self, a: u128, b: u128, ops: &mut OpCounter) -> u128 {
        ops.fadd += 1;
        if a >= self.r - b {
            a - (self.r - b)
        } else {
            a + b
        }
    }

    #[inline]
    pub fn sub(&self, a: u128, b: u128, ops: &mut OpCounter) -> u128 {
        ops.fadd += 1;
        if a >= b {
            a - b
        } else {
            self.r - (b - a)
        }
    }

    #[inline]
    pub fn neg(&self, a: u128, ops: &mut OpCounter) -> u128 {
        if a == 0 {
            0
        } else {
            ops.fadd += 1;
            self.r - a
        }
    }

    #[inline]
    pub fn mul(&self, a: u128, b: u128, ops: &mut OpCounter) -> u128 {
        ops.fmul += 1;
        mul_mod_u128_uncounted(a, b, self.r)
    }

    #[inline]
    pub fn sqr(&self, a: u128, ops: &mut OpCounter) -> u128 {
        ops.fsqr += 1;
        mul_mod_u128_uncounted(a, a, self.r)
    }

    #[inline]
    pub fn inv(&self, a: u128, ops: &mut OpCounter) -> u128 {
        debug_assert!(a != 0 && a < self.r);
        ops.finv += 1;
        let (mut r0, mut r1) = (self.r as i128, a as i128);
        let (mut t0, mut t1) = (0i128, 1i128);
        while r1 != 0 {
            let q = r0 / r1;
            (r0, r1) = (r1, r0 - q * r1);
            (t0, t1) = (t1, t0 - q * t1);
        }
        debug_assert_eq!(r0, 1);
        t0.rem_euclid(self.r as i128) as u128
    }
}

/// Pure-Rust base-`2^64` non-negative big integer for exact Multi-Prime CRT `Z`-relation-lattice
/// determinant reconstruction and Euclidean `gcd` (zero external dependencies).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct BigUint {
    /// Little-endian `u64` limbs; normalized so highest limb is non-zero.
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

    pub fn from_u128(v: u128) -> Self {
        let lo = v as u64;
        let hi = (v >> 64) as u64;
        if hi != 0 {
            Self {
                limbs: vec![lo, hi],
            }
        } else {
            Self::from_u64(lo)
        }
    }

    pub fn is_zero(&self) -> bool {
        self.limbs.is_empty()
    }

    pub fn to_u128(&self) -> Option<u128> {
        match self.limbs.len() {
            0 => Some(0),
            1 => Some(u128::from(self.limbs[0])),
            2 => Some(u128::from(self.limbs[0]) | (u128::from(self.limbs[1]) << 64)),
            _ => None,
        }
    }

    fn trim(&mut self) {
        while self.limbs.last() == Some(&0) {
            self.limbs.pop();
        }
    }

    pub fn cmp_val(&self, other: &Self) -> Ordering {
        match self.limbs.len().cmp(&other.limbs.len()) {
            Ordering::Equal => {
                for i in (0..self.limbs.len()).rev() {
                    match self.limbs[i].cmp(&other.limbs[i]) {
                        Ordering::Equal => {}
                        non_eq => return non_eq,
                    }
                }
                Ordering::Equal
            }
            ord => ord,
        }
    }

    pub fn add(&self, rhs: &Self) -> Self {
        let n = self.limbs.len().max(rhs.limbs.len());
        let mut out = Vec::with_capacity(n + 1);
        let mut carry = 0u128;
        for i in 0..n {
            let a = self.limbs.get(i).copied().unwrap_or(0) as u128;
            let b = rhs.limbs.get(i).copied().unwrap_or(0) as u128;
            let s = a + b + carry;
            out.push(s as u64);
            carry = s >> 64;
        }
        if carry != 0 {
            out.push(carry as u64);
        }
        let mut res = Self { limbs: out };
        res.trim();
        res
    }

    pub fn sub(&self, rhs: &Self) -> Self {
        assert!(self.cmp_val(rhs) != Ordering::Less);
        let mut out = Vec::with_capacity(self.limbs.len());
        let mut borrow = 0i128;
        for (i, &limb_a) in self.limbs.iter().enumerate() {
            let a = limb_a as i128;
            let b = rhs.limbs.get(i).copied().unwrap_or(0) as i128;
            let d = a - b - borrow;
            if d < 0 {
                out.push((d + (1i128 << 64)) as u64);
                borrow = 1;
            } else {
                out.push(d as u64);
                borrow = 0;
            }
        }
        let mut res = Self { limbs: out };
        res.trim();
        res
    }

    pub fn mul_u64(&self, m: u64) -> Self {
        if self.is_zero() || m == 0 {
            return Self::zero();
        }
        let mut out = Vec::with_capacity(self.limbs.len() + 1);
        let mut carry = 0u128;
        let m128 = u128::from(m);
        for &limb in &self.limbs {
            let prod = u128::from(limb) * m128 + carry;
            out.push(prod as u64);
            carry = prod >> 64;
        }
        if carry != 0 {
            out.push(carry as u64);
        }
        let mut res = Self { limbs: out };
        res.trim();
        res
    }

    pub fn rem_u64(&self, m: u64) -> u64 {
        let mut rem = 0u128;
        let m128 = u128::from(m);
        for &limb in self.limbs.iter().rev() {
            rem = ((rem << 64) | u128::from(limb)) % m128;
        }
        rem as u64
    }

    pub fn div_rem_u64(&self, m: u64) -> (Self, u64) {
        assert!(m > 0);
        if self.is_zero() {
            return (Self::zero(), 0);
        }
        let mut q = vec![0u64; self.limbs.len()];
        let mut rem = 0u128;
        let m128 = u128::from(m);
        for i in (0..self.limbs.len()).rev() {
            let cur = (rem << 64) | u128::from(self.limbs[i]);
            q[i] = (cur / m128) as u64;
            rem = cur % m128;
        }
        let mut res = Self { limbs: q };
        res.trim();
        (res, rem as u64)
    }

    fn shr1(&mut self) {
        let mut carry = 0u64;
        for limb in self.limbs.iter_mut().rev() {
            let next_carry = *limb & 1;
            *limb = (*limb >> 1) | (carry << 63);
            carry = next_carry;
        }
        self.trim();
    }

    fn shl1(&mut self) {
        let mut carry = 0u64;
        for limb in self.limbs.iter_mut() {
            let next_carry = *limb >> 63;
            *limb = (*limb << 1) | carry;
            carry = next_carry;
        }
        if carry != 0 {
            self.limbs.push(carry);
        }
    }

    #[inline]
    fn is_even(&self) -> bool {
        self.limbs.first().copied().unwrap_or(0) & 1 == 0
    }

    /// Stein binary GCD over arbitrary-precision `BigUint`.
    pub fn gcd(mut a: Self, mut b: Self) -> Self {
        if a.is_zero() {
            return b;
        }
        if b.is_zero() {
            return a;
        }
        let mut shift = 0u32;
        while a.is_even() && b.is_even() {
            a.shr1();
            b.shr1();
            shift += 1;
        }
        while a.is_even() {
            a.shr1();
        }
        while !b.is_zero() {
            while b.is_even() {
                b.shr1();
            }
            if a.cmp_val(&b) == Ordering::Greater {
                std::mem::swap(&mut a, &mut b);
            }
            b = b.sub(&a);
        }
        for _ in 0..shift {
            a.shl1();
        }
        a
    }

    /// Reconstruct unique signed integer `|X|` in `(-M/2, M/2]` from residues `x_i == X mod q_i`
    /// (`q_i` pairwise coprime 30-bit primes) via Garner's mixed-radix CRT algorithm.
    pub fn garner_abs_from_residues(primes: &[u64], residues: &[u64], ops: &mut OpCounter) -> Self {
        let k = primes.len();
        assert_eq!(residues.len(), k);
        let mut v = vec![0u64; k];
        for i in 0..k {
            let qi = primes[i];
            let mut cur = residues[i] % qi;
            for j in 0..i {
                let qj = primes[j];
                ops.fmul += 2;
                ops.fadd += 1;
                let diff = if cur >= (v[j] % qi) {
                    cur - (v[j] % qi)
                } else {
                    cur + qi - (v[j] % qi)
                };
                let inv_qj = inv_mod_u64(qj % qi, qi).expect("coprime CRT primes");
                ops.finv += 1;
                cur = ((u128::from(diff) * u128::from(inv_qj)) % u128::from(qi)) as u64;
            }
            v[i] = cur;
        }
        let mut x = Self::zero();
        let mut m_prod = Self::from_u64(1);
        for i in (0..k).rev() {
            x = x.mul_u64(primes[i]).add(&Self::from_u64(v[i]));
            m_prod = m_prod.mul_u64(primes[i]);
        }
        let mut half_m = m_prod.clone();
        half_m.shr1();
        if x.cmp_val(&half_m) == Ordering::Greater {
            m_prod.sub(&x)
        } else {
            x
        }
    }
}

/// Zero-`fmul` binary quadratic-reciprocity integer Jacobi symbol `(a | n)` for odd `n >= 3`
/// (Pellet 1878 / Stickelberger 1897 discriminant-parity prefilter, 0 field multiplications).
pub fn jacobi_symbol_u64(mut a: u64, mut n: u64) -> i8 {
    debug_assert!(n >= 3 && (n & 1) == 1);
    a %= n;
    if a == 0 {
        return 0;
    }
    let mut sign: i8 = 1;
    while a != 0 {
        let tz = a.trailing_zeros();
        if (tz & 1) == 1 {
            let n_mod8 = n & 7;
            if n_mod8 == 3 || n_mod8 == 5 {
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
    }
    if n == 1 {
        sign
    } else {
        0
    }
}

/// Fixed 256-bit unsigned integer accumulator `[lo, m1, m2, hi]` (little-endian `u64` limbs)
/// for CSR row-wise **delayed modular reduction** in `b = 8` / `b = 4` Block Wiedemann.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct U256 {
    pub limbs: [u64; 4],
}

impl U256 {
    pub const ZERO: Self = Self { limbs: [0; 4] };

    #[inline]
    pub fn add_u128(&mut self, val: u128) {
        let lo = val as u64;
        let hi = (val >> 64) as u64;
        let (s0, c0) = self.limbs[0].overflowing_add(lo);
        self.limbs[0] = s0;
        let (s1, c1a) = self.limbs[1].overflowing_add(hi);
        let (s1b, c1b) = s1.overflowing_add(u64::from(c0));
        self.limbs[1] = s1b;
        let mut carry = u64::from(c1a) + u64::from(c1b);
        if carry != 0 {
            let (s2, c2) = self.limbs[2].overflowing_add(carry);
            self.limbs[2] = s2;
            carry = u64::from(c2);
            if carry != 0 {
                self.limbs[3] = self.limbs[3].wrapping_add(carry);
            }
        }
    }

    /// Multiply two `u128` integers (`a, b < 2^{128}`) and accumulate into `self`.
    #[inline]
    pub fn add_mul_u128(&mut self, a: u128, b: u128) {
        if a <= u128::from(u64::MAX) && b <= u128::from(u64::MAX) {
            self.add_u128(a * b);
            return;
        }
        let a0 = a as u64;
        let a1 = (a >> 64) as u64;
        let b0 = b as u64;
        let b1 = (b >> 64) as u64;

        self.add_u128(u128::from(a0) * u128::from(b0));
        let (mid, mid_carry) =
            (u128::from(a0) * u128::from(b1)).overflowing_add(u128::from(a1) * u128::from(b0));
        // Shift mid left by 64 bits:
        let (s1, c1) = self.limbs[1].overflowing_add(mid as u64);
        self.limbs[1] = s1;
        let (s2, c2a) = self.limbs[2].overflowing_add((mid >> 64) as u64);
        let (s2b, c2b) = s2.overflowing_add(u64::from(c1));
        self.limbs[2] = s2b;
        let top = u128::from(a1) * u128::from(b1)
            + u128::from(c2a)
            + u128::from(c2b)
            + (u128::from(mid_carry) << 64);
        let (s2c, c2c) = self.limbs[2].overflowing_add(top as u64);
        self.limbs[2] = s2c;
        self.limbs[3] = self.limbs[3].wrapping_add((top >> 64) as u64 + u64::from(c2c));
    }

    /// Single end-of-row modular reduction `self mod r` (`1 <= r <= u128::MAX`).
    #[inline]
    pub fn rem_mod_r(&self, r: u128) -> u128 {
        if self.limbs[2] == 0 && self.limbs[3] == 0 {
            let v = (u128::from(self.limbs[1]) << 64) | u128::from(self.limbs[0]);
            return v % r;
        }
        let mut rem = 0u128;
        if r < (1u128 << 96) {
            for &limb in self.limbs.iter().rev() {
                if limb == 0 && rem == 0 {
                    continue;
                }
                for shift in [32u32, 0u32] {
                    let chunk = u128::from((limb >> shift) & 0xFFFF_FFFF);
                    rem = ((rem << 32) | chunk) % r;
                }
            }
        } else if r < (1u128 << 112) {
            for &limb in self.limbs.iter().rev() {
                if limb == 0 && rem == 0 {
                    continue;
                }
                for shift in [48u32, 32u32, 16u32, 0u32] {
                    let chunk = u128::from((limb >> shift) & 0xFFFF);
                    rem = ((rem << 16) | chunk) % r;
                }
            }
        } else {
            for &limb in self.limbs.iter().rev() {
                if limb == 0 && rem == 0 {
                    continue;
                }
                for shift in [56u32, 48, 40, 32, 24, 16, 8, 0] {
                    let chunk = u128::from((limb >> shift) & 0xFF);
                    rem = ((rem << 8) | chunk) % r;
                }
            }
        }
        rem
    }
}
