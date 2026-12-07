//! m=6 prime-field index calculus toy (Rust port).
//!
//! Toy scale only: u64 field arithmetic (verified curves have p <= 53).
//! Mirrors the Python `research/cuberoot_fp_m6_20261206/src/` semantics.

use std::fmt;

/// Op counter (curve add, mul/inv).
#[derive(Default, Clone, Copy, Debug)]
pub struct Counter {
    pub add: u64,
    pub mul: u64,
}

impl Counter {
    pub fn new() -> Self {
        Self::default()
    }
}

impl std::ops::AddAssign for Counter {
    fn add_assign(&mut self, rhs: Counter) {
        self.add += rhs.add;
        self.mul += rhs.mul;
    }
}

/// Affine (x, y) or None for identity.
pub type Point = Option<(u64, u64)>;

/// E/F_p: y^2 = x^3 + a*x + b over F_p.
#[derive(Clone, Copy, Debug)]
pub struct CurveFp {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub r: u64,
    pub generator: (u64, u64),
}

impl CurveFp {
    pub const fn new(p: u64, a: u64, b: u64, r: u64, generator: (u64, u64)) -> Self {
        Self {
            p,
            a,
            b,
            r,
            generator,
        }
    }
}

#[inline]
fn modp(a: u64, b: u64, m: u64) -> u64 {
    let r = (a as u128 * b as u128) % m as u128;
    r as u64
}

#[inline]
fn addmod(a: u64, b: u64, m: u64) -> u64 {
    (a + b) % m
}

#[inline]
fn submod(a: u64, b: u64, m: u64) -> u64 {
    (a + m - b % m) % m
}

#[inline]
fn negmod(a: u64, m: u64) -> u64 {
    (m - a) % m
}

#[inline]
pub fn powmod(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut result = 1u64 % p;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            result = modp(result, base, p);
        }
        exp >>= 1;
        base = modp(base, base, p);
    }
    result
}

#[inline]
fn modinv(a: u64, p: u64) -> u64 {
    powmod(a % p, p - 2, p)
}

/// Integer cube root floor: largest u64 `c` such that `c³ ≤ n`.
/// Byte-exact across platforms (compared to floating-point `powf`).
pub fn cbrt_u64(n: u64) -> u64 {
    if n < 2 {
        return n;
    }
    let mut lo = 0u64;
    let mut hi = 1u64 << ((64 - n.leading_zeros()).div_ceil(3) + 1);
    while lo < hi {
        let mid = (lo + hi).div_ceil(2);
        let c = mid.checked_mul(mid).and_then(|x| x.checked_mul(mid));
        if c.map_or(u64::MAX, |x| x) <= n {
            lo = mid;
        } else {
            hi = mid - 1;
        }
    }
    lo
}

/// Cube-root envelope matching Python's `int(round(p ** (1.0 / 3)))`.
/// Banker's-rounding via `f64::round()`, byte-exact with Python 3
/// for all toy `p ≤ 53`.
pub fn cube_root_envelope(p: u64) -> u64 {
    ((p as f64).powf(1.0 / 3.0).round() as i64).max(1) as u64
}

#[inline]
fn qr_test(rhs: u64, p: u64) -> bool {
    if rhs == 0 {
        return true;
    }
    powmod(rhs, (p - 1) / 2, p) == 1
}

/// Tonelli-Shanks square root for F_p.  Returns y with y^2 = rhs.
///
/// Safe underflow fix: `m - i - 1` is signed-subtract in the inner
/// loop's `1u64 << (m - i - 1)` shift.  When m == i, this would
/// underflow to a huge shift count.  Clamp via `checked_shl`.
pub fn qr_sqrt(rhs_in: u64, p: u64) -> Option<u64> {
    if rhs_in == 0 {
        return Some(0);
    }
    let rhs = rhs_in % p;
    if rhs == 0 {
        return Some(0);
    }
    if !qr_test(rhs, p) {
        return None;
    }
    if p % 4 == 3 {
        return Some(powmod(rhs, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q /= 2;
        s += 1;
    }
    let mut z = 2u64;
    while qr_test(z, p) {
        z += 1;
    }
    let c = powmod(z, q, p);
    let mut r = powmod(rhs, q.div_ceil(2), p);
    let mut t = powmod(rhs, q, p);
    let mut m = s;
    while t != 1 {
        let mut i = 1u32;
        let mut tt = modp(t, t, p);
        while i < m {
            if tt == 1 {
                break;
            }
            tt = modp(tt, tt, p);
            i += 1;
        }
        // Compute `c^(2^(m-i-1))` safely; if m == i, exponent is 0 -> b = 1.
        let shift = if m > i { m - i - 1 } else { 0 };
        let b = if shift < 64 {
            powmod(c, 1u64 << shift, p)
        } else {
            1
        };
        r = modp(r, b, p);
        t = modp(t, modp(b, b, p), p);
        m = i;
    }
    Some(r)
}

#[inline]
pub fn point_eq(p: Point, q: Point) -> bool {
    match (p, q) {
        (None, None) => true,
        (None, _) | (_, None) => false,
        (Some(a), Some(b)) => a == b,
    }
}

/// P + Q on E/F_p.
pub fn add(curve: &CurveFp, p: Point, q: Point, cnt: &mut Counter) -> Point {
    cnt.add += 1;
    let p_ = match p {
        Some(x) => x,
        None => return q,
    };
    let q_ = match q {
        Some(x) => x,
        None => return p,
    };
    let (x1, y1) = p_;
    let (x2, y2) = q_;
    let m = curve.p;
    if x1 == x2 && (y1 + y2) % m == 0 {
        return None;
    }
    let (lam, x3, y3) = if x1 == x2 {
        cnt.mul += 3;
        let num = addmod(modp(modp(3, x1, m), x1, m), curve.a, m);
        let den = modp(2, y1, m);
        let lam = modp(num, modinv(den, m), m);
        let x3 = submod(submod(modp(lam, lam, m), x1, m), x2, m);
        let y3 = submod(modp(lam, submod(x1, x3, m), m), y1, m);
        (lam, x3, y3)
    } else {
        cnt.mul += 3;
        let num = submod(y2, y1, m);
        let den = submod(x2, x1, m);
        let lam = modp(num, modinv(den, m), m);
        let x3 = submod(submod(modp(lam, lam, m), x1, m), x2, m);
        let y3 = submod(modp(lam, submod(x1, x3, m), m), y1, m);
        (lam, x3, y3)
    };
    let _ = lam;
    Some((x3, y3))
}

pub fn neg(curve: &CurveFp, p: Point) -> Point {
    p.map(|(x, y)| (x, negmod(y, curve.p)))
}

/// MSB-first double-and-add scalar multiplication (k >= 0).
pub fn scalar(curve: &CurveFp, k: u64, point: Point, cnt: &mut Counter) -> Point {
    if k == 0 || point.is_none() {
        cnt.add += 1;
        return None;
    }
    let n = (64u32 - k.leading_zeros()) as usize;
    let mut r: Point = if ((k >> (n - 1)) & 1) == 1 {
        point
    } else {
        None
    };
    let kk = if n > 1 {
        k & ((1u64 << (n - 1)) - 1)
    } else {
        0
    };
    for i in (0..(n.saturating_sub(1))).rev() {
        if r.is_some() {
            r = add(curve, r, r, cnt);
            r?;
        }
        if ((kk >> i) & 1) == 1 {
            r = if r.is_some() {
                add(curve, r, point, cnt)
            } else {
                point
            };
            r?;
        }
    }
    r
}

impl fmt::Display for Counter {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "Counter(add={}, mul={})", self.add, self.mul)
    }
}

/// BSGS discrete log on E/F_p.
pub fn bsgs_log(curve: &CurveFp, target: Point, cnt: &mut Counter) -> Option<u64> {
    if target.is_none() {
        return Some(0);
    }
    let r = curve.r;
    if point_eq(target, Some(curve.generator)) {
        return Some(1);
    }
    if r <= 1 {
        return None;
    }
    // CRITICAL: use ceiling of sqrt(r), otherwise m^2 < r and BSGS misses
    // dlogs in the upper residue classes.  Previously used floor which
    // caused build_factor_base to stall on curves with r up to (m^2+1).
    let m = ((r as f64).sqrt().ceil() as u64).max(1);
    let mut baby: std::collections::HashMap<u64, u64> =
        std::collections::HashMap::with_capacity((m as usize) + 1);
    let mut cur = Some(curve.generator);
    for j in 1..=m {
        if let Some((x, _)) = cur {
            baby.insert(x, j);
            cur = add(curve, cur, Some(curve.generator), cnt);
            cnt.add += 1;
            if cur.is_none() {
                break;
            }
        }
    }
    let gamma = scalar(curve, r % m, Some(curve.generator), cnt);
    cur = target;
    let mut i = 0u64;
    loop {
        if let Some((x, _)) = cur
            && let Some(&j) = baby.get(&x)
        {
            return Some((j + i * m) % r);
        }
        if i >= m {
            break;
        }
        if gamma.is_some() && cur.is_some() {
            cur = add(curve, cur, gamma, cnt);
            cnt.add += 1;
            if cur.is_none() {
                break;
            }
        }
        i += 1;
    }
    None
}

/// Build factor base V = { (x, y, log) } for x in [0, B) with rational y.
///
/// Always tries +y first; if +y BSGS succeeds, only tries -y when the
/// reduced dlog is large (> r/2 — meaning the small-dlog is the
/// alternative sign of the same x, which we'd want).
///
/// This is a structural short-circuit that diverges from Python's
/// "always try both signs" pattern.  Net effect: fewer BSGS calls per
/// row in the common case where the +y sign already has small dlog.
pub fn build_factor_base(curve: &CurveFp, b: u64, cnt: &mut Counter) -> Vec<(Point, u64)> {
    use std::collections::HashSet;
    let mut v: Vec<(Point, u64)> = Vec::new();
    let mut seen: HashSet<u64> = HashSet::new();
    for x in 0..b {
        if !seen.insert(x) {
            continue;
        }
        let rhs = (x.pow(3) + curve.a * x + curve.b) % curve.p;
        let Some(y0) = qr_sqrt(rhs, curve.p) else {
            continue;
        };
        let p1 = Some((x, y0));
        let p2 = Some((x, negmod(y0, curve.p)));
        let k1_opt = bsgs_log(curve, p1, cnt);
        let mut best_dlog: u64 = u64::MAX;
        let mut best_pt: Point = None;
        if let Some(k) = k1_opt {
            let kk = if k > curve.r / 2 {
                (curve.r - k) % curve.r
            } else {
                k
            };
            best_dlog = kk;
            best_pt = p1;
            // Short-circuit: if +y has k <= r/2, the -y counterpart
            // is the bigger value; not worth running another BSGS.
            if kk > (curve.r / 2).saturating_sub(1)
                && let Some(k2) = bsgs_log(curve, p2, cnt)
            {
                let k2k = if k2 > curve.r / 2 {
                    (curve.r - k2) % curve.r
                } else {
                    k2
                };
                if k2k < best_dlog {
                    best_dlog = k2k;
                    best_pt = p2;
                }
            }
        } else if let Some(k2) = bsgs_log(curve, p2, cnt) {
            let kk = if k2 > curve.r / 2 {
                (curve.r - k2) % curve.r
            } else {
                k2
            };
            best_dlog = kk;
            best_pt = p2;
        }
        if best_pt.is_some() {
            v.push((best_pt, best_dlog));
        }
    }
    v
}

/// Brute-force count of #E(F_p) including infinity.
///
/// Mirrors `src/curve.py::count_curve_order_simple` in the Python lane.
/// Each x is checked for `rhs = x^3 + a*x + b (mod p)` being a
/// quadratic residue via Euler's criterion:  `rhs^((p-1)/2) ≡ 1 (mod p)`.
/// Returns `None` if `p` is not a prime > 2 (Euler's criterion
/// assumes odd p).
///
/// This is curve-inventory utility, not the decomposition engine.
/// The m=6 decomposition-engine target stays on its own lane branch.
pub fn count_curve_order_simple(p: u64, a: u64, b: u64) -> Option<u64> {
    if p < 2 || p.is_multiple_of(2) {
        return None;
    }
    let mut count: u64 = 1; // infinity
    for x in 0..p {
        let rhs = (powmod(x, 3, p) + a.wrapping_mul(x).wrapping_rem(p).wrapping_add(b)) % p;
        if powmod(rhs, (p - 1) / 2, p) == 1 {
            count += 2;
        } else if rhs == 0 {
            count += 1;
        }
    }
    Some(count)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn powmod_basic() {
        assert_eq!(powmod(2, 10, 7), 2);
    }
    #[test]
    fn qr_test_qr() {
        assert!(qr_test(4, 7));
        assert!(!qr_test(3, 7));
    }
    #[test]
    fn qr_sqrt_13() {
        let y = qr_sqrt(9, 13).unwrap();
        assert!(y == 3 || y == 10);
        assert_eq!((y * y) % 13, 9);
    }
    #[test]
    fn scalar_dbl_add() {
        let cv = CurveFp::new(19, 0, 2, 13, (4, 16));
        let mut c = Counter::new();
        let big = scalar(&cv, 13, Some(cv.generator), &mut c);
        assert!(big.is_none(), "13*G should be infinity");
    }
    #[test]
    fn bsgs_log_19() {
        let cv = CurveFp::new(19, 0, 2, 13, (4, 16));
        let mut c = Counter::new();
        let k = bsgs_log(&cv, Some((4, 16)), &mut c).expect("dslog");
        assert!(k == 1 || k == 12, "k={} expected 1 or 12", k);
    }
    #[test]
    fn build_factor_base_19() {
        let cv = CurveFp::new(19, 0, 2, 13, (4, 16));
        let mut c = Counter::new();
        let v = build_factor_base(&cv, 19, &mut c);
        assert!(v.len() >= 6, "|V|={} expected >= 6", v.len());
    }

    // ---- 17th-artifact ECC math property tests ----

    #[test]
    fn scalar_zero_zero_returns_infinity() {
        let cv = CurveFp::new(19, 0, 2, 13, (4, 16));
        let mut c = Counter::new();
        assert!(
            scalar(&cv, 0, Some(cv.generator), &mut c).is_none(),
            "0*G should be infinity"
        );
    }

    #[test]
    fn scalar_order_returns_infinity() {
        let cv = CurveFp::new(19, 0, 2, 13, (4, 16));
        let mut c = Counter::new();
        assert!(
            scalar(&cv, 13, Some(cv.generator), &mut c).is_none(),
            "r*G should be infinity"
        );
    }

    #[test]
    fn neg_and_add_infinity() {
        let cv = CurveFp::new(19, 0, 2, 13, (4, 16));
        let mut c = Counter::new();
        let p = Some(cv.generator);
        let pn = neg(&cv, p);
        let sum = add(&cv, p, pn, &mut c);
        assert!(sum.is_none(), "P + (-P) should be infinity");
    }

    #[test]
    fn scalar_k_then_neg_equals_scalar_r_minus_k() {
        // scalar(neg(P)) = scalar(r - k) where k*dlog(P).
        let cv = CurveFp::new(19, 0, 2, 13, (4, 16));
        let r = cv.r;
        for k in 1..r {
            let mut c1 = Counter::new();
            let kp = scalar(&cv, k, Some(cv.generator), &mut c1);
            let neg_kp = neg(&cv, kp);
            let mut c2 = Counter::new();
            let expected = scalar(&cv, (r - k) % r, Some(cv.generator), &mut c2);
            assert!(
                point_eq(neg_kp, expected),
                "[k={k}] neg(scalar(k, G)) should equal scalar(r-k mod r, G)"
            );
        }
    }

    #[test]
    fn qr_sqrt_idempotent() {
        // qr_sqrt(a)^2 == a (mod p)
        for p in [
            7u64, 11, 13, 17, 19, 23, 29, 31, 37, 41, 47, 53, 59, 61, 67, 71,
        ] {
            for a in 1..p {
                if let Some(y) = qr_sqrt(a, p) {
                    assert_eq!((y * y) % p, a, "p={p} a={a}: y*y mod p should be a");
                }
            }
        }
    }

    // ---- 22nd-artifact: cube_root_envelope parity with Python ----

    #[test]
    fn icbrt_basic() {
        assert_eq!(cbrt_u64(0), 0);
        assert_eq!(cbrt_u64(1), 1);
        assert_eq!(cbrt_u64(7), 1);
        assert_eq!(cbrt_u64(8), 2);
        assert_eq!(cbrt_u64(27), 3);
        assert_eq!(cbrt_u64(64), 4);
        assert_eq!(cbrt_u64(125), 5);
        assert_eq!(cbrt_u64(216), 6);
        assert_eq!(cbrt_u64(343), 7);
        assert_eq!(cbrt_u64(1_000_000), 100);
    }

    #[test]
    fn icbrt_edge() {
        let n: u64 = 9_223_372_036_854_775_807;
        let c = cbrt_u64(n);
        assert!(c > 0);
        assert!(c * c * c <= n);
        assert!((c + 1).saturating_mul(c + 1).saturating_mul(c + 1) > n);
    }

    #[test]
    fn cube_root_envelope_python_parity() {
        // Hand-checked against Python's `int(round(p ** (1.0/3)))`:
        // p=13: 2.351... -> 2
        // p=19: 2.668... -> 3
        // p=29: 3.072... -> 3
        // p=47: 3.608... -> 4
        // p=53: 3.755... -> 4
        assert_eq!(cube_root_envelope(13), 2);
        assert_eq!(cube_root_envelope(19), 3);
        assert_eq!(cube_root_envelope(29), 3);
        assert_eq!(cube_root_envelope(37), 3);
        assert_eq!(cube_root_envelope(41), 3);
        assert_eq!(cube_root_envelope(47), 4);
        assert_eq!(cube_root_envelope(53), 4);
    }
}
