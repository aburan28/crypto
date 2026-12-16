use std::sync::atomic::{AtomicU64, Ordering};

pub const ADD: usize = 0;
pub const MUL: usize = 1;
pub const SQ: usize = 2;
pub const INV: usize = 3;
pub const GADD: usize = 4;
pub const GDBL: usize = 5;
pub const NEG: usize = 6;
pub const PROBE: usize = 7;
pub const CMP: usize = 8;
pub const LABEL: usize = 9;
pub const NCLASS: usize = 10;
pub const CLASS_NAMES: [&str; NCLASS] = [
    "field_add",
    "field_mul",
    "field_sq",
    "field_inv",
    "group_add",
    "group_double",
    "group_neg",
    "hash_probe",
    "compare",
    "label_op",
];

const ZERO: AtomicU64 = AtomicU64::new(0);
static COUNTS: [AtomicU64; NCLASS] = [ZERO; NCLASS];

pub type Counts = [u64; NCLASS];

#[inline]
pub fn bump(i: usize) {
    COUNTS[i].fetch_add(1, Ordering::Relaxed);
}

pub fn snap() -> Counts {
    let mut c = [0u64; NCLASS];
    for (i, slot) in c.iter_mut().enumerate() {
        *slot = COUNTS[i].load(Ordering::Relaxed);
    }
    c
}

pub fn since(before: &Counts) -> Counts {
    let now = snap();
    let mut d = [0u64; NCLASS];
    for i in 0..NCLASS {
        d[i] = now[i] - before[i];
    }
    d
}

pub fn add_counts(acc: &mut Counts, d: &Counts) {
    for i in 0..NCLASS {
        acc[i] += d[i];
    }
}

#[derive(Clone, Copy, Debug)]
pub struct F {
    pub p: u64,
}

impl F {
    #[inline]
    pub fn mulr(&self, a: u64, b: u64) -> u64 {
        ((a as u128 * b as u128) % self.p as u128) as u64
    }

    /// Raw (uncounted) exponentiation.
    pub fn powr(&self, mut a: u64, mut e: u64) -> u64 {
        let mut r = 1 % self.p;
        a %= self.p;
        while e > 0 {
            if e & 1 == 1 {
                r = self.mulr(r, a);
            }
            a = self.mulr(a, a);
            e >>= 1;
        }
        r
    }

    pub fn from_i64(&self, x: i64) -> u64 {
        let p = self.p as i128;
        (((x as i128 % p) + p) % p) as u64
    }

    #[inline]
    pub fn add(&self, a: u64, b: u64) -> u64 {
        bump(ADD);
        let s = a + b;
        if s >= self.p {
            s - self.p
        } else {
            s
        }
    }

    #[inline]
    pub fn sub(&self, a: u64, b: u64) -> u64 {
        bump(ADD);
        if a >= b {
            a - b
        } else {
            a + self.p - b
        }
    }

    #[inline]
    pub fn neg(&self, a: u64) -> u64 {
        bump(ADD);
        if a == 0 {
            0
        } else {
            self.p - a
        }
    }

    #[inline]
    pub fn mul(&self, a: u64, b: u64) -> u64 {
        bump(MUL);
        self.mulr(a, b)
    }

    #[inline]
    pub fn sq(&self, a: u64) -> u64 {
        bump(SQ);
        self.mulr(a, a)
    }

    pub fn inv(&self, a: u64) -> u64 {
        bump(INV);
        self.powr(a, self.p - 2)
    }

    /// Counted exponentiation (each multiply/square is charged).
    pub fn pow(&self, mut a: u64, mut e: u64) -> u64 {
        let mut r = 1 % self.p;
        a %= self.p;
        while e > 0 {
            if e & 1 == 1 {
                r = self.mul(r, a);
            }
            e >>= 1;
            if e > 0 {
                a = self.sq(a);
            }
        }
        r
    }

    pub fn legendre(&self, a: u64) -> i32 {
        if a == 0 {
            0
        } else if self.pow(a, (self.p - 1) / 2) == 1 {
            1
        } else {
            -1
        }
    }

    pub fn legendre_raw(&self, a: u64) -> i32 {
        if a == 0 {
            0
        } else if self.powr(a, (self.p - 1) / 2) == 1 {
            1
        } else {
            -1
        }
    }

    pub fn nonresidue(&self) -> u64 {
        let mut n = 2u64;
        loop {
            if self.legendre_raw(n) == -1 {
                return n;
            }
            n += 1;
        }
    }

    /// Tonelli-Shanks with counted operations; `nu` is a fixed non-residue.
    pub fn sqrt(&self, a: u64, nu: u64) -> Option<u64> {
        if a == 0 {
            return Some(0);
        }
        if self.legendre(a) != 1 {
            return None;
        }
        let mut q = self.p - 1;
        let mut s = 0u32;
        while q % 2 == 0 {
            q /= 2;
            s += 1;
        }
        let mut m = s;
        let mut c = self.pow(nu, q);
        let mut t = self.pow(a, q);
        let mut r = self.pow(a, (q + 1) / 2);
        while t != 1 {
            let mut i = 0u32;
            let mut tt = t;
            while tt != 1 {
                tt = self.sq(tt);
                i += 1;
            }
            let mut b = c;
            for _ in 0..(m - i - 1) {
                b = self.sq(b);
            }
            m = i;
            c = self.sq(b);
            t = self.mul(t, c);
            r = self.mul(r, b);
        }
        Some(r)
    }
}

/// Label arithmetic modulo the prime group order r (counted as label ops).
pub fn ladd(a: u64, b: u64, m: u64) -> u64 {
    bump(LABEL);
    let s = a + b;
    if s >= m {
        s - m
    } else {
        s
    }
}

pub fn lsub(a: u64, b: u64, m: u64) -> u64 {
    bump(LABEL);
    if a >= b {
        a - b
    } else {
        a + m - b
    }
}

pub fn lneg(a: u64, m: u64) -> u64 {
    lsub(0, a, m)
}

pub fn lmul(a: u64, b: u64, m: u64) -> u64 {
    bump(LABEL);
    ((a as u128 * b as u128) % m as u128) as u64
}

pub fn linv(a: u64, m: u64) -> u64 {
    bump(LABEL);
    F { p: m }.powr(a, m - 2)
}

fn mulmod(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % m as u128) as u64
}

fn powmod(mut a: u64, mut e: u64, m: u64) -> u64 {
    let mut r = 1 % m;
    a %= m;
    while e > 0 {
        if e & 1 == 1 {
            r = mulmod(r, a, m);
        }
        a = mulmod(a, a, m);
        e >>= 1;
    }
    r
}

pub fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    let small = [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
    for &p in &small {
        if n % p == 0 {
            return n == p;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while d % 2 == 0 {
        d /= 2;
        s += 1;
    }
    'outer: for &a in &small {
        let mut x = powmod(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        for _ in 1..s {
            x = mulmod(x, x, n);
            if x == n - 1 {
                continue 'outer;
            }
        }
        return false;
    }
    true
}
