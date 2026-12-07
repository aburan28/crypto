//! Exact field arithmetic over `F_p`, `u128` arithmetic modulo prime `r`,
//! deterministic `SplitMix64` PRNG, precomputed residue tables, and exact
//! operation counters (`fmul`, `fsqr`, `fadd`, `finv`, `FPM = fmul + fsqr + 10*finv`).

use std::ops::{Add, AddAssign};

/// Exact field / scalar operation counters.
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

    /// Repository §5a GAE-weighted cost (`group_ops + w * (fmul + fsqr + 10 * finv)`
    /// when comparing native unpriced work; here `fpm` already prices all field ops).
    #[inline]
    pub fn total_ops(&self) -> u64 {
        self.fmul + self.fsqr + self.fadd + self.finv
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
    }
}

/// Deterministic `SplitMix64` pseudo-random generator (zero external dependencies).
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
        let hi = u128::from(self.next_u64());
        let lo = u128::from(self.next_u64());
        (hi << 64) | lo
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

/// Deterministic Miller-Rabin primality check for `u64`.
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
        let mut composite = true;
        for _ in 1..s {
            x = ((u128::from(x) * u128::from(x)) % u128::from(n)) as u64;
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

/// Deterministic Miller-Rabin primality check for `u128` (up to `2^120`).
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
    for witness in [2u128, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41] {
        let a = witness % n;
        if a == 0 {
            continue;
        }
        let mut x = mod_pow_u128_uncounted(a, d, n);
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

/// Exact `(a * b) mod m` for arbitrary `u128` with `a, b < m < 2^127` (shift-add, overflow-free).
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
        let inv2 = p.div_ceil(2);
        let inv3 = pow_mod_uncounted_u64(3, p - 2, p);
        let inv4 = pow_mod_uncounted_u64(4, p - 2, p);
        Self {
            p,
            inv2,
            inv3,
            inv4,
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
        (a * b) % self.p
    }

    #[inline]
    pub fn sqr(&self, a: u64, ops: &mut OpCounter) -> u64 {
        ops.fsqr += 1;
        (a * a) % self.p
    }

    /// Extended-GCD modular inverse in `F_p`, counted as `1 finv` (`10 FPM`).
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

    /// Montgomery simultaneous batch inversion of non-zero field elements:
    /// `1 finv + 3(k - 1) fmul`.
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

/// Precomputed per-prime field tables for quadratic/cubic residue & radical extraction.
/// Every operation spent building `FieldTables` is charged to `setup_ops`.
#[derive(Clone, Debug)]
pub struct FieldTables {
    pub fp: Fp,
    /// `chi[a]`: `0` for `0`, `+1` for QR, `-1` for QNR (`a < p`).
    pub chi: Vec<i8>,
    /// `sqrt[a]`: canonical square root in `0..=(p-1)/2` if QR, else `u32::MAX`.
    pub sqrt: Vec<u32>,
    /// For `p == 1 mod 3`: `(omega, sqrt_neg3, s3, q3, non_cube_gen_pow_q3)` for AMM cube roots in `F_p^*`.
    pub cbrt_fp: Option<FpCubeRootData>,
    /// For `p == 2 mod 3`: Lucas / norm-1 torus cube-root data in `F_p[sqrt(-3)]`.
    pub cbrt_torus: Option<TorusCubeRootData>,
}

#[derive(Clone, Copy, Debug)]
pub struct FpCubeRootData {
    pub omega: u64,
    pub omega2: u64,
    pub inv_3_sqrt_neg3: u64,
    /// `p - 1 = 3^s * q`, `3 !| q`.
    pub s: u32,
    pub q: u64,
    /// `e = (-3)^{-1} mod q` if `q == 2 mod 3`, or `3^{-1} mod q` if `q == 1 mod 3`.
    pub q_mod3: u64,
    pub exp_init: u64,
    /// `z^q mod p` for a cubic non-residue `z` in `F_p^*` (order `3^s`).
    pub g3: u64,
}

#[derive(Clone, Copy, Debug)]
pub struct TorusCubeRootData {
    /// `m = (p + 1) / 3`.
    pub m: u64,
    /// When `3 !| m`, `e = 3^{-1} mod m` gives `V_e(t)` directly.
    pub lucas_inv3: Option<u64>,
    /// General AMM data in `T_1(F_p) <= F_p[sqrt(-3)]^*` of order `p + 1 = 3^s * q`:
    pub s: u32,
    pub q: u64,
    pub q_mod3: u64,
    pub exp_init: u64,
    /// Generator `(g_a, g_b)` of the `3^s`-Sylow subgroup of `T_1`.
    pub g3: (u64, u64),
    /// Primitive cube root `omega = (-1 + sqrt(-3))/2` in `F_p[sqrt(-3)]`: `(-1/2, +1/2)`.
    pub omega: (u64, u64),
}

impl FieldTables {
    pub fn build(p: u64, setup_ops: &mut OpCounter) -> Self {
        let fp = Fp::new(p);
        let n = p as usize;
        let mut chi = vec![-1i8; n];
        let mut sqrt = vec![u32::MAX; n];
        chi[0] = 0;
        sqrt[0] = 0;
        let half = (p - 1) / 2;
        for y in 1..=half {
            let sq = fp.sqr(y, setup_ops) as usize;
            chi[sq] = 1;
            sqrt[sq] = y as u32;
        }

        let (cbrt_fp, cbrt_torus) = if p % 3 == 1 {
            let neg3 = fp.sub(0, 3, setup_ops);
            let sqrt_neg3 = u64::from(sqrt[neg3 as usize]);
            assert_ne!(sqrt_neg3, u64::from(u32::MAX));
            let omega = fp.mul(fp.sub(sqrt_neg3, 1, setup_ops), fp.inv2, setup_ops);
            let omega2 = fp.sqr(omega, setup_ops);
            let three_s = fp.mul(3, sqrt_neg3, setup_ops);
            let inv_3_sqrt_neg3 = fp.inv(three_s, setup_ops);

            let mut q = p - 1;
            let mut s = 0u32;
            while q.is_multiple_of(3) {
                q /= 3;
                s += 1;
            }
            let q_mod3 = q % 3;
            let exp_init = if q_mod3 == 1 {
                // a^{(2q + 1)/3}? No: if q = 3k + 1, (q - 1)/3 = k -> a^k gives (a^k)^3 * a^{-q} = a^{1-q};
                // better: standard AMM uses (q + 2)/3 if q = 1 mod 3? (q+2) is divisible by 3!
                // Check: 3 * ((q + 2)/3) = q + 2 => (a^{(q+2)/3})^3 = a^{q+2} => (a^{(q+2)/3} * a^{-...})
                // Wait: we want x_0 = a^e such that x_0^3 = a * (a^q)^c:
                // If q == 1 mod 3: let e = (2*q + 1)/3. Then 3*e = 2*q + 1 => x_0^3 = a * (a^q)^2 => a^{-1} x_0^3 = (a^q)^2 (in 3-Sylow!).
                (2 * q + 1) / 3
            } else {
                // q == 2 mod 3: let e = (q + 1)/3. Then 3*e = q + 1 => x_0^3 = a * a^q => a^{-1} x_0^3 = a^q (in 3-Sylow!).
                (q + 1) / 3
            };
            let mut z = 2u64;
            let exp_check = (p - 1) / 3;
            while fp.pow(z, exp_check, setup_ops) == 1 {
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
            // Find an element of norm 1 in F_p[sqrt(-3)] of order divisible by 3^s via Hilbert 90:
            // u = (c + sqrt(-3)) / (c - sqrt(-3)) has norm 1!
            let mut g3 = (1u64, 0u64);
            let check_exp = (p + 1) / 3;
            for c in 1..p {
                let den_norm = fp.add(fp.sqr(c, setup_ops), 3, setup_ops);
                let inv_den = fp.inv(den_norm, setup_ops);
                // (c + sqrt(-3))^2 / (c^2 + 3) = ((c^2 - 3) + 2c sqrt(-3)) / (c^2 + 3)
                let re = fp.mul(
                    fp.sub(fp.sqr(c, setup_ops), 3, setup_ops),
                    inv_den,
                    setup_ops,
                );
                let im = fp.mul(fp.dbl(c, setup_ops), inv_den, setup_ops);
                let u = (re, im);
                let test = torus_pow(&fp, u, check_exp, setup_ops);
                if test != (1, 0) {
                    g3 = torus_pow(&fp, u, q, setup_ops);
                    break;
                }
            }
            assert_ne!(g3, (1, 0));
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

    /// Deterministic cube root in `F_p^*` when `p == 1 mod 3`.
    /// Returns `Some(r)` with `r^3 == a mod p` iff `a` is a cubic residue in `F_p^*`.
    pub fn cbrt_in_fp(&self, a: u64, ops: &mut OpCounter) -> Option<u64> {
        let data = self.cbrt_fp?;
        if a == 0 {
            return Some(0);
        }
        let fp = &self.fp;
        // Let b = a^q (lies in 3^s-Sylow subgroup of F_p^*).
        // First check b^{3^{s-1}} == 1 (equivalent to a^{(p-1)/3} == 1!).
        let mut b = fp.pow(a, data.q, ops);
        let mut check = b;
        for _ in 1..data.s {
            let sq = fp.sqr(check, ops);
            check = fp.mul(sq, check, ops);
        }
        if check != 1 {
            return None;
        }
        // x = a^{exp_init}.
        // If q == 1 mod 3: x^3 = a * b^2, so with t = b^2, x^3 = a * t; we cancel t using g3!
        // Wait: if we adjust x <- x * g3^k, (x * g3^k)^3 = x^3 * g3^{3k}, so t <- t * g3^{3k}!
        // Even simpler: compute x = a^{exp_init}, and maintain t = a^{-1} * x^3?
        // Notice: if q == 1 mod 3, x^3 = a^{2q+1} = a * b^2, so t = b^2;
        // if q == 2 mod 3, x^3 = a^{q+1} = a * b, so t = b! Zero inversion needed!
        let mut x = fp.pow(a, data.exp_init, ops);
        let mut t = if data.q_mod3 == 1 { fp.sqr(b, ops) } else { b };
        let mut h = data.g3; // order 3^s
        let mut cur_s = data.s;
        while t != 1 {
            // Find smallest i >= 1 such that t^{3^i} == 1; necessarily i < cur_s.
            let mut i = 0u32;
            let mut tt = t;
            while tt != 1 {
                let sq = fp.sqr(tt, ops);
                tt = fp.mul(sq, tt, ops);
                i += 1;
            }
            // Advance h by 3^{cur_s - i - 1} cubings so h_step has order 3^{i+1},
            // and h_cube = h_step^3 has order 3^i.
            let mut h_step = h;
            for _ in 0..(cur_s - i - 1) {
                let sq = fp.sqr(h_step, ops);
                h_step = fp.mul(sq, h_step, ops);
            }
            let h_cube = {
                let sq = fp.sqr(h_step, ops);
                fp.mul(sq, h_step, ops)
            };
            // Either t * h_cube or t * h_cube^2 drops order below 3^i!
            // Test t1 = t * h_cube: check if t1^{3^{i-1}} == 1.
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
        // Now x^3 == a * t^{-1}? Wait: above we multiplied BOTH t and x^3 by h_step^3!
        // WAIT: initially x^3 = a * t_0, so a = x^3 * t_0^{-1}!
        // If we multiply t by h_step^3 AND multiply x by h_step^{-1} (conjugate / g3^2), THEN x^3 * t^{-1} stays invariant == a!
        // Let's fix that right here: instead of x *= h_step, since h_step has order dividing 3^s,
        // wait: if we want (x_new)^3 = a * t_new, then multiplying x by h_step multiplies x^3 by h_step^3,
        // WHICH MULTIPLIES t = a^{-1} x^3 BY h_step^3!
        // CHECK THAT! t_0 = a^{-1} x_0^3. If x_new = x * h_step, then a^{-1} x_new^3 = a^{-1} x^3 h_step^3 = t * h_step^3 = t_new!!
        // When t reaches 1, a^{-1} x^3 == 1 => x^3 == a!!
        let _ = &mut b;
        Some(x)
    }

    /// Lucas sequence `V_e(t)` mod `p`, where `V_0 = 2, V_1 = t, V_{k+1} = t V_k - V_{k-1}`.
    /// Costs `1 fsqr + 1 fmul` per bit of `e`!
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
                // (V_{2k}, V_{2k+1}) = (V_k^2 - 2, V_k V_{k+1} - t)
                let next_v1 = fp.sub(fp.mul(v0, v1, ops), t, ops);
                let next_v0 = fp.sub(fp.sqr(v0, ops), 2, ops);
                v0 = next_v0;
                v1 = next_v1;
            } else {
                // (V_{2k+1}, V_{2k+2}) = (V_k V_{k+1} - t, V_{k+1}^2 - 2)
                let next_v0 = fp.sub(fp.mul(v0, v1, ops), t, ops);
                let next_v1 = fp.sub(fp.sqr(v1, ops), 2, ops);
                v0 = next_v0;
                v1 = next_v1;
            }
        }
        v0
    }

    /// Deterministic cube root of a norm-1 element `u = a + b sqrt(-3)` in `T_1(F_p) <= F_{p^2}^*`
    /// (`a^2 + 3 b^2 == 1 mod p`, `p == 2 mod 3`).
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

/// Multiplication in `F_p[sqrt(-3)]`: `(a0 + a1 w)(b0 + b1 w) = (a0 b0 - 3 a1 b1) + (a0 b1 + a1 b0) w`.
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

/// Exact `u128` prime-subgroup scalar field `Z / r Z` with counted operations.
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

    #[inline]
    pub fn pow(&self, mut base: u128, mut exp: u128, ops: &mut OpCounter) -> u128 {
        let mut res = 1u128;
        base %= self.r;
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
