//! Prime-field `F_p` arithmetic with exact operation counters (`fmul`, `fsqr`, `fadd`, `finv`,
//! `FPM = fmul + fsqr + 10 * finv`), Tonelli-Shanks square roots, and Montgomery batch inversion.

/// Exact operation counter across relation collection, prefilters, root finding, sieve updates,
/// linear algebra, target descent, and verification.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct OpCounter {
    pub fmul: u64,
    pub fsqr: u64,
    pub fadd: u64,
    pub finv: u64,
    pub jacobian_ops: u64,
    pub la_mul: u64,
    pub la_add: u64,
    pub la_inv: u64,
}

impl OpCounter {
    #[inline]
    pub const fn fpm(&self) -> u64 {
        self.fmul + self.fsqr + 10 * self.finv
    }

    #[inline]
    pub fn add_assign(&mut self, other: &Self) {
        self.fmul += other.fmul;
        self.fsqr += other.fsqr;
        self.fadd += other.fadd;
        self.finv += other.finv;
        self.jacobian_ops += other.jacobian_ops;
        self.la_mul += other.la_mul;
        self.la_add += other.la_add;
        self.la_inv += other.la_inv;
    }

    #[inline]
    pub fn delta_since(&self, start: &Self) -> Self {
        Self {
            fmul: self.fmul - start.fmul,
            fsqr: self.fsqr - start.fsqr,
            fadd: self.fadd - start.fadd,
            finv: self.finv - start.finv,
            jacobian_ops: self.jacobian_ops - start.jacobian_ops,
            la_mul: self.la_mul - start.la_mul,
            la_add: self.la_add - start.la_add,
            la_inv: self.la_inv - start.la_inv,
        }
    }

    #[inline]
    pub fn charge_la_mul(&mut self, count: u64, limb_weight: u64) {
        self.la_mul += count;
        self.fmul += count * limb_weight;
    }

    #[inline]
    pub fn charge_la_add(&mut self, count: u64, limb_weight: u64) {
        self.la_add += count;
        self.fadd += count * limb_weight;
    }

    #[inline]
    pub fn charge_la_inv(&mut self, count: u64, limb_weight: u64) {
        self.la_inv += count;
        self.finv += count * limb_weight;
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Fp {
    pub p: u64,
    pub non_residue: u64,
}

impl Fp {
    pub fn new(p: u64) -> Self {
        assert!(p > 2 && (p & 1) == 1, "Fp modulus must be an odd prime > 2");
        let mut nr = 2u64;
        while pow_raw(nr, (p - 1) / 2, p) != p - 1 {
            nr += 1;
        }
        Self { p, non_residue: nr }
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
            self.p - (b - a)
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
    pub fn mul(&self, a: u64, b: u64, ops: &mut OpCounter) -> u64 {
        ops.fmul += 1;
        (((a as u128) * (b as u128)) % (self.p as u128)) as u64
    }

    #[inline]
    pub fn sqr(&self, a: u64, ops: &mut OpCounter) -> u64 {
        ops.fsqr += 1;
        (((a as u128) * (a as u128)) % (self.p as u128)) as u64
    }

    pub fn pow(&self, mut base: u64, mut exp: u64, ops: &mut OpCounter) -> u64 {
        base %= self.p;
        let mut acc = 1u64;
        while exp > 0 {
            if (exp & 1) == 1 {
                acc = self.mul(acc, base, ops);
            }
            exp >>= 1;
            if exp > 0 {
                base = self.sqr(base, ops);
            }
        }
        acc
    }

    pub fn inv(&self, a: u64, ops: &mut OpCounter) -> u64 {
        let a = a % self.p;
        assert!(a != 0, "Fp::inv(0)");
        ops.finv += 1;
        inv_raw(a, self.p)
    }

    /// Legendre symbol in `{-1, 0, +1}`, charged via modular exponentiation.
    pub fn legendre(&self, a: u64, ops: &mut OpCounter) -> i8 {
        let a = a % self.p;
        if a == 0 {
            return 0;
        }
        let e = self.pow(a, (self.p - 1) / 2, ops);
        if e == 1 {
            1
        } else {
            -1
        }
    }

    /// Counted Tonelli-Shanks square root in `F_p`, returning canonical root `y <= (p-1)/2`.
    pub fn sqrt(&self, a: u64, ops: &mut OpCounter) -> Option<u64> {
        let a = a % self.p;
        if a == 0 {
            return Some(0);
        }
        if (self.p & 3) == 3 {
            let r = self.pow(a, (self.p + 1) / 4, ops);
            if self.sqr(r, ops) == a {
                return Some(r.min(self.p - r));
            }
            return None;
        }
        if self.legendre(a, ops) != 1 {
            return None;
        }
        let mut q = self.p - 1;
        let mut s = 0u32;
        while (q & 1) == 0 {
            q >>= 1;
            s += 1;
        }
        let mut z = self.pow(self.non_residue, q, ops);
        let mut m = s;
        let mut c = z;
        let mut t = self.pow(a, q, ops);
        let mut r = self.pow(a, q.div_ceil(2), ops);
        while t != 1 {
            let mut i = 1u32;
            let mut tmp = self.sqr(t, ops);
            while tmp != 1 {
                tmp = self.sqr(tmp, ops);
                i += 1;
                if i >= m {
                    return None;
                }
            }
            let mut b = c;
            for _ in 0..(m - i - 1) {
                b = self.sqr(b, ops);
            }
            m = i;
            c = self.sqr(b, ops);
            t = self.mul(t, c, ops);
            r = self.mul(r, b, ops);
            z = c;
            let _ = z;
        }
        Some(r.min(self.p - r))
    }

    /// Montgomery batch inversion of `vals`, leaving `0` mapped to `0` and inverting all `k`
    /// non-zero entries in `1 finv + 3*(k-1) fmul`.
    pub fn batch_inv(&self, vals: &[u64], ops: &mut OpCounter) -> Vec<u64> {
        let n = vals.len();
        let mut out = vec![0u64; n];
        let mut prefix = Vec::with_capacity(n);
        let mut nz_indices = Vec::with_capacity(n);
        let mut acc = 1u64;
        for (i, &v) in vals.iter().enumerate() {
            let vm = v % self.p;
            if vm != 0 {
                prefix.push(acc);
                if nz_indices.is_empty() {
                    acc = vm;
                } else {
                    acc = self.mul(acc, vm, ops);
                }
                nz_indices.push(i);
            }
        }
        if nz_indices.is_empty() {
            return out;
        }
        let mut inv_acc = self.inv(acc, ops);
        for k in (0..nz_indices.len()).rev() {
            let idx = nz_indices[k];
            if k == 0 {
                out[idx] = inv_acc;
            } else {
                out[idx] = self.mul(inv_acc, prefix[k], ops);
                inv_acc = self.mul(inv_acc, vals[idx] % self.p, ops);
            }
        }
        out
    }

    /// Multiplicative primitive root of `F_p^*` (uncounted setup helper).
    pub fn primitive_root(&self) -> u64 {
        let mut n = self.p - 1;
        let mut factors = Vec::new();
        let mut d = 2u64;
        while d * d <= n {
            if n.is_multiple_of(d) {
                factors.push(d);
                while n.is_multiple_of(d) {
                    n /= d;
                }
            }
            d += if d == 2 { 1 } else { 2 };
        }
        if n > 1 {
            factors.push(n);
        }
        'cand: for g in 2..self.p {
            for &q in &factors {
                if pow_raw(g, (self.p - 1) / q, self.p) == 1 {
                    continue 'cand;
                }
            }
            return g;
        }
        unreachable!("every odd prime has a primitive root")
    }
}

#[inline]
pub fn pow_raw(mut base: u64, mut exp: u64, p: u64) -> u64 {
    base %= p;
    let mut acc = 1u64;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = (((acc as u128) * (base as u128)) % (p as u128)) as u64;
        }
        base = (((base as u128) * (base as u128)) % (p as u128)) as u64;
        exp >>= 1;
    }
    acc
}

#[inline]
pub fn inv_raw(a: u64, p: u64) -> u64 {
    let mut r0 = p as i128;
    let mut r1 = (a % p) as i128;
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
    assert_eq!(r0, 1, "inv_raw non-invertible");
    t0.rem_euclid(p as i128) as u64
}
