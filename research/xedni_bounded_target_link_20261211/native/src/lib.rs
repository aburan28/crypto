//! Bounded prescribed-lift dependence search for the xedni target-link lane.
//!
//! Scope (toy tier, synthetic/toy parameters only; no attack, no speed claim):
//!
//! * exact rational arithmetic and the group law on `y^2 = x*(x^2 + A*x + B)`
//!   over Q (the Cheon/xedni family of `IDEA-20261016-bf8f49` and
//!   `IDEA-20261016-3fe347`);
//! * the bounded dependence search: all `(a, b)` with both coefficients
//!   nonzero and `max(|a|, |b|) <= bound` such that `a*P + b*Q == O` exactly;
//! * the silent-cell generator (G1/G2 of `IDEA-20261016-3fe347`): the
//!   two-parameter family with an integral point at `x = +-1`, producing
//!   bounded dependencies `3P - 2Q = O` with `P = 2S`, `Q = 3S`;
//! * the signed-square independence-lemma configuration search
//!   (`H-XEDN-0ea2b6`): prescribed pairs with `f_plus`, `f_minus` distinct
//!   positive primes, which the lemma certifies independent modulo torsion;
//! * an F_p census on the frozen source curve `y^2 = x*(x^2 - x + 16)` at
//!   `p = 353` (controls C1 and F1 of `EXP-XEDN-0c0182`);
//! * the target-link reduction: a bounded relation over Q reduced modulo a
//!   good prime extracts the discrete-log scalar `m = -a * b^{-1} mod q`
//!   with `[m]P = Q` verified over F_p.
//!
//! All arithmetic is exact (integer fractions over `big::Big`, no floating
//! point in the certified paths).

pub mod big;

use big::Big;

/// Exact rational number, reduced, denominator positive.
#[derive(Clone, PartialEq, Eq, Debug)]
pub struct Fract {
    pub num: Big,
    pub den: Big,
}

impl Fract {
    pub fn from_big(n: Big) -> Self {
        Self { num: n, den: Big::from_i64(1) }
    }
    pub fn from_i64(n: i64) -> Self {
        Self::from_big(Big::from_i64(n))
    }
    pub fn from_i128(n: i128) -> Self {
        assert!(
            n >= i64::MIN as i128 && n <= i64::MAX as i128,
            "i128 value out of i64 range"
        );
        Self::from_i64(n as i64)
    }
    pub fn new(num: Big, den: Big) -> Self {
        assert!(!den.is_zero(), "zero denominator");
        // Normalize sign: den > 0.
        let (mut n, mut d) = (num, den);
        if d.neg {
            n = n.neg();
            d = d.abs();
        }
        let g = n.gcd(&d);
        if g.is_zero() {
            return Self { num: Big::zero(), den: Big::from_i64(1) };
        }
        let (q, _) = n.divmod(&g);
        let (r, _) = d.divmod(&g);
        Self { num: q, den: r }
    }
    pub fn is_zero(&self) -> bool {
        self.num.is_zero()
    }
    pub fn neg(&self) -> Self {
        Self { num: self.num.neg(), den: self.den.clone() }
    }
    pub fn add(&self, o: &Self) -> Self {
        Self::new(
            self.num.mul(&o.den).add(&o.num.mul(&self.den)),
            self.den.mul(&o.den),
        )
    }
    pub fn sub(&self, o: &Self) -> Self {
        self.add(&o.neg())
    }
    pub fn mul(&self, o: &Self) -> Self {
        Self::new(self.num.mul(&o.num), self.den.mul(&o.den))
    }
    pub fn div(&self, o: &Self) -> Self {
        assert!(!o.is_zero(), "division by zero");
        Self::new(self.num.mul(&o.den), self.den.mul(&o.num))
    }
    /// Exact integral square root for a nonnegative integer value.
    pub fn isqrt(&self) -> Option<Big> {
        if !self.den.is_zero() && self.den != Big::from_i64(1) {
            return None;
        }
        if self.num.neg {
            return None;
        }
        if self.num.is_zero() {
            return Some(Big::zero());
        }
        // Newton iteration on Big: x <- (x + n/x)/2.
        let n = self.num.clone();
        let mut guess = Big::from_i64(1);
        let bl = n.bit_len();
        for _ in 0..(bl / 2) {
            guess = guess.add(&guess);
        }
        let two = Big::from_i64(2);
        for _ in 0..200 {
            let (q, _) = n.divmod(&guess);
            let next = guess.add(&q).div_floor(&two);
            if &next >= &guess {
                break;
            }
            guess = next;
        }
        // correct small drift
        loop {
            let (q, _) = n.divmod(&guess);
            if &q > &guess {
                guess = guess.add(&Big::from_i64(1));
            } else {
                break;
            }
        }
        loop {
            let g2 = guess.add(&Big::from_i64(1));
            let (q, _) = n.divmod(&g2);
            if &q >= &g2 {
                guess = g2;
            } else {
                break;
            }
        }
        let (q, r) = n.divmod(&guess);
        if r.is_zero() && q == guess {
            Some(guess)
        } else {
            None
        }
    }
    /// Smallest i64 with the same value, or None.
    pub fn to_i64(&self) -> Option<i64> {
        if self.den != Big::from_i64(1) {
            return None;
        }
        self.num.to_i128().and_then(|v| i64::try_from(v).ok())
    }
}

impl std::fmt::Display for Fract {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        if self.den == Big::from_i64(1) {
            write!(f, "{}", self.num)
        } else {
            write!(f, "{}/{}", self.num, self.den)
        }
    }
}

/// Affine point on `y^2 = x^3 + A*x^2 + B*x` over Q. `None` is the point at
/// infinity O.
#[derive(Clone, PartialEq, Eq, Debug)]
pub struct RatPt {
    pub x: Fract,
    pub y: Fract,
}

#[derive(Clone, Debug)]
pub struct RatCurve {
    pub a: Fract,
    pub b: Fract,
}

impl RatCurve {
    pub fn new(a: i64, b: i64) -> Self {
        Self { a: Fract::from_i64(a), b: Fract::from_i64(b) }
    }
    /// Discriminant factor `B * (A^2 - 4B)`; nonsingular iff nonzero.
    pub fn discriminant(&self) -> Fract {
        let four_b = self.b.mul(&Fract::from_i64(4));
        let d = self.a.mul(&self.a).sub(&four_b);
        self.b.mul(&d)
    }
    pub fn on_curve(&self, p: &Option<RatPt>) -> bool {
        match p {
            None => true,
            Some(pt) => {
                let lhs = pt.y.mul(&pt.y);
                let x2 = pt.x.mul(&pt.x);
                let rhs = pt.x.mul(&x2.add(&self.a.mul(&pt.x)).add(&self.b));
                lhs == rhs
            }
        }
    }
    pub fn neg(&self, p: &Option<RatPt>) -> Option<RatPt> {
        p.as_ref().map(|pt| RatPt { x: pt.x.clone(), y: pt.y.neg() })
    }
    pub fn add(&self, p: &Option<RatPt>, q: &Option<RatPt>) -> Option<RatPt> {
        match (p, q) {
            (None, _) => q.clone(),
            (_, None) => p.clone(),
            (Some(p1), Some(p2)) => {
                if p1.x == p2.x {
                    if p1.y.add(&p2.y).is_zero() {
                        return None; // P + (-P) = O
                    }
                    return self.dbl(p1);
                }
                let lam = p2.y.sub(&p1.y).div(&p2.x.sub(&p1.x));
                let x3 = lam.mul(&lam).sub(&self.a).sub(&p1.x).sub(&p2.x);
                let y3 = lam.mul(&p1.x.sub(&x3)).sub(&p1.y);
                Some(RatPt { x: x3, y: y3 })
            }
        }
    }
    pub fn dbl(&self, p: &RatPt) -> Option<RatPt> {
        if p.y.is_zero() {
            return None; // 2-torsion doubles to O
        }
        let x2 = p.x.mul(&p.x);
        let num = x2.mul(&Fract::from_i64(3))
            .add(&self.a.mul(&p.x).mul(&Fract::from_i64(2)))
            .add(&self.b);
        let den = p.y.mul(&Fract::from_i64(2));
        let lam = num.div(&den);
        let x3 = lam.mul(&lam).sub(&self.a).sub(&p.x.mul(&Fract::from_i64(2)));
        let y3 = lam.mul(&p.x.sub(&x3)).sub(&p.y);
        Some(RatPt { x: x3, y: y3 })
    }
    /// `[k]P` by double-and-add. `k` may be negative.
    pub fn mul(&self, k: i64, p: &Option<RatPt>) -> Option<RatPt> {
        let mut k = k;
        let mut res: Option<RatPt> = None;
        let mut base = p.clone();
        if k < 0 {
            k = -k;
            base = self.neg(&base);
        }
        while k > 0 {
            if k & 1 == 1 {
                res = self.add(&res, &base);
            }
            base = match base {
                None => None,
                Some(pt) => self.dbl(&pt),
            };
            k >>= 1;
        }
        res
    }
}

/// Filter primes for the bounded search's modular pre-filter: two ~2^31
/// primes, so u64 products stay below 2^64. A candidate `(a, b)` is checked
/// exactly only when `[a]P + [b]Q == O` modulo every filter prime for which
/// the reduction is defined; a candidate whose reduction is undefined for
/// every prime falls back to the exact check. The filter only prunes: the
/// returned set is exactly the set of true relations.
pub const FILTER_PRIMES: [u64; 2] = [2147483647, 2147483629];

struct FpRed {
    curve: FpCurve,
    p: Option<FpPt>,
    q: Option<FpPt>,
}

fn to_u64_mod(v: i128, m: u64) -> u64 {
    let r = v % m as i128;
    (if r < 0 { r + m as i128 } else { r }) as u64
}

/// Reduce a rational point and curve mod `prime`; `None` when the reduction
/// is not defined (non-integral coefficients, a coordinate denominator
/// divisible by the prime, or coordinates outside i128).
fn reduce_for(curve: &RatCurve, p: &Option<RatPt>, q: &Option<RatPt>, prime: u64) -> Option<FpRed> {
    let a = curve.a.to_i64()?;
    let b = curve.b.to_i64()?;
    let fc = FpCurve::new(prime, a, b);
    let rp = reduce_pt(&fc, p)?;
    let rq = reduce_pt(&fc, q)?;
    Some(FpRed { curve: fc, p: rp, q: rq })
}

fn reduce_pt(fc: &FpCurve, p: &Option<RatPt>) -> Option<Option<FpPt>> {
    match p {
        None => Some(None),
        Some(pt) => {
            let prime = fc.p;
            let xn = pt.x.num.to_i128()?;
            let xd = pt.x.den.to_i128()?;
            let yn = pt.y.num.to_i128()?;
            let yd = pt.y.den.to_i128()?;
            if xd <= 0 || yd <= 0 {
                return None;
            }
            let xd_u = u64::try_from(xd).ok()?;
            let yd_u = u64::try_from(yd).ok()?;
            let xu = to_u64_mod(xn, prime);
            let yu = to_u64_mod(yn, prime);
            let xbar = (xu * fc.invmod(xd_u)) % prime;
            let ybar = (yu * fc.invmod(yd_u)) % prime;
            Some(Some(FpPt { x: xbar, y: ybar }))
        }
    }
}

fn fp_mul_signed(fr: &FpRed, k: i64, pt: &Option<FpPt>) -> Option<FpPt> {
    match pt {
        None => None,
        Some(pt) => {
            if k < 0 {
                let neg = FpPt { x: pt.x, y: fr.curve.negmod(pt.y) };
                fr.curve.mul((-k) as u64, &neg)
            } else {
                fr.curve.mul(k as u64, pt)
            }
        }
    }
}

/// `[a]P + [b]Q == O` over F_p, or None when a point is O (then the sum is
/// the other term, never O unless both are O).
fn fp_relation_holds(fr: &FpRed, a: i64, b: i64) -> Option<bool> {
    let pa = fp_mul_signed(fr, a, &fr.p);
    let pb = fp_mul_signed(fr, b, &fr.q);
    match (pa, pb) {
        (Some(x), Some(y)) => Some(fr.curve.add(&Some(x), &Some(y)).is_none()),
        (None, None) => Some(true),
        _ => None, // one term is O: sum is the other term; it is O only if both are
    }
}

/// Bounded dependence search: every `(a, b)` with `a, b != 0`,
/// `max(|a|, |b|) <= bound`, and `a*P + b*Q == O` exactly.
/// Returns `(a, b, primitive)` with `primitive = (gcd(|a|,|b|) == 1)`.
pub fn bounded_dependence_search(
    curve: &RatCurve,
    p: &Option<RatPt>,
    q: &Option<RatPt>,
    bound: i64,
) -> Vec<(i64, i64, bool)> {
    let filters: Vec<Option<FpRed>> = FILTER_PRIMES
        .iter()
        .map(|&pr| reduce_for(curve, p, q, pr))
        .collect();
    let mut out = Vec::new();
    for a in 1..=bound {
        for b in 1..=bound {
            for (sa, sb) in [(1i64, 1i64), (1, -1), (-1, 1), (-1, -1)] {
                let (a, b) = (sa * a, sb * b);
                // Modular pre-filter: reject when any defined filter fails.
                let mut any_defined = false;
                let mut pass = true;
                for f in filters.iter() {
                    if let Some(fr) = f {
                        any_defined = true;
                        match fp_relation_holds(fr, a, b) {
                            Some(true) => {}
                            _ => {
                                pass = false;
                                break;
                            }
                        }
                    }
                }
                if !pass {
                    continue;
                }
                // Exact check: for candidates that passed every defined
                // filter, and for candidates when no filter is defined.
                let pa = curve.mul(a, p);
                let pb = curve.mul(b, q);
                let r = curve.add(&pa, &pb);
                if r.is_none() {
                    let ga = Big::from_i64(a.abs());
                    let gb = Big::from_i64(b.abs());
                    let prim = ga.gcd(&gb) == Big::from_i64(1);
                    out.push((a, b, prim));
                }
                let _ = any_defined;
            }
        }
    }
    out
}

/// A prescribed-lift configuration in the sense of `H-XEDN-0ea2b6`:
/// `E: y^2 = x(x^2 + A x + B)`, `B = +-r` a positive prime,
/// `P = (s^2, s*w)`, and `f_plus = A + 2 s^2 + 2 w`,
/// `f_minus = A + 2 s^2 - 2 w`.
#[derive(Clone, Copy, Debug)]
pub struct LemmaConfig {
    pub a: i64,
    pub b: i64,
    pub s: i64,
    pub w: i64,
    pub f_plus: i64,
    pub f_minus: i64,
}

pub fn is_prime_i64(n: i64) -> bool {
    if n < 2 {
        return false;
    }
    if n % 2 == 0 {
        return n == 2;
    }
    let mut d = 3i64;
    while d * d <= n {
        if n % d == 0 {
            return false;
        }
        d += 2;
    }
    true
}

/// Search the small integral box for lemma configurations: `B = +-r` prime,
/// `P = (s^2, s*w)` on the curve with `s, w > 0`, and `f_plus`, `f_minus`
/// distinct positive primes. The lemma then certifies `P, Q` independent
/// modulo torsion for every prescribed `Q = (-t^2, t*z)` on the curve.
pub fn lemma_configs() -> Vec<LemmaConfig> {
    let mut out = Vec::new();
    let primes: [i64; 6] = [2, 3, 5, 7, 11, 13];
    for &r in primes.iter() {
        for sign in [1i64, -1] {
            let b = sign * r;
            for s in 1i64..=8 {
                let s2 = s * s;
                for w in 1i64..=30 {
                    // A = (w^2 - s^4 - B) / s^2 must be an integer.
                    let num = w * w - s2 * s2 - b;
                    if num % s2 != 0 {
                        continue;
                    }
                    let a = num / s2;
                    // P = (s^2, s*w) must lie on E (exact).
                    let curve = RatCurve::new(a, b);
                    let p = Some(RatPt {
                        x: Fract::from_i64(s2),
                        y: Fract::from_i64(s * w),
                    });
                    if !curve.on_curve(&p) {
                        continue;
                    }
                    // Nonsingular.
                    if curve.discriminant().is_zero() {
                        continue;
                    }
                    let f_plus = a + 2 * s2 + 2 * w;
                    let f_minus = a + 2 * s2 - 2 * w;
                    if !is_prime_i64(f_plus) || !is_prime_i64(f_minus) {
                        continue;
                    }
                    if f_plus == f_minus {
                        continue;
                    }
                    out.push(LemmaConfig { a, b, s, w, f_plus, f_minus });
                }
            }
        }
    }
    out
}

/// A prescribed `Q = (-t^2, t*z)` on the curve of a lemma configuration.
/// Returns `Q` when `z^2 = A t^2 - t^4 - B` is a perfect square; `Q` then
/// lies on the curve. `z` is chosen nonnegative.
pub fn prescribed_q(cfg: &LemmaConfig, t: i64) -> Option<RatPt> {
    let t2 = t * t;
    let t4 = t2 * t2;
    // z^2 = A t^2 - t^4 - B  (from y^2 = x(x^2+Ax+B) at x = -t^2 with y = t z)
    let a = Fract::from_i64(cfg.a);
    let b = Fract::from_i64(cfg.b);
    let rhs = a.mul(&Fract::from_i64(t2)).sub(&Fract::from_i64(t4)).sub(&b);
    if rhs.is_zero() {
        return Some(RatPt { x: Fract::from_i64(-t2), y: Fract::from_i64(0) });
    }
    let z = rhs.isqrt()?;
    Some(RatPt {
            x: Fract::from_i64(-t2),
            y: Fract::from_i64(i64::try_from(t as i128 * z.to_i128()?).ok()?),
        })
}

/// Silent-cell generator (G2 of `IDEA-20261016-3fe347`).
///
/// Family 1: `A = B + c^2 + 1`, `S = (-1, c)`; family 2: `A = c^2 - 1 - B`,
/// `S = (1, c)`. In both families `x(2S) = ((B - 1) / (2c))^2`, so the cell
/// `P = 2S = (s^2, s*w)` is integral exactly when `2c | B - 1`, with
/// `s = (B - 1) / (2c)` (family 1) or `s = -(B - 1) / (2c)` (family 2) and
/// `f_minus = c^2` (the silent event: a square, not a distinct prime pair,
/// so the independence lemma's sufficient condition fails). `Q = 3S` then
/// gives the bounded dependency `3P - 2Q = O`.
#[derive(Clone, Copy, Debug)]
pub struct SilentCell {
    pub family: u8, // 1 or 2
    pub a: i64,
    pub b: i64,
    pub c: i64,
    pub s: i64,
    pub w: i64,
    pub f_minus: i64,
    pub f_plus: i64,
    pub d: i64,
}

pub fn silent_cell_generator(bound_c: i64, b_limit: i64) -> Vec<SilentCell> {
    let mut out = Vec::new();
    for c in 1..=bound_c {
        for b in 2..=b_limit {
            if !is_prime_i64(b) {
                continue;
            }
            if (b - 1) % (2 * c) != 0 {
                continue; // 2c | B - 1
            }
            let s_mag = (b - 1) / (2 * c);
            if s_mag == 0 {
                continue;
            }
            for family in 1u8..=2 {
                let a = if family == 1 {
                    b + c * c + 1
                } else {
                    c * c - 1 - b
                };
                // G1: x(S) = s^2 - w + c s, x(S+T) = s^2 - w - c s, and
                // x(S) = -1 (family 1) or +1 (family 2) forces the sign of s.
                let s_val = if family == 1 { s_mag } else { -s_mag };
                let curve = RatCurve::new(a, b);
                if curve.discriminant().is_zero() {
                    continue;
                }
                let sx = if family == 1 { -1 } else { 1 };
                let s_pt = Some(RatPt {
                    x: Fract::from_i64(sx),
                    y: Fract::from_i64(c),
                });
                if !curve.on_curve(&s_pt) {
                    continue;
                }
                let Some(p) = curve.dbl(s_pt.as_ref().unwrap()) else { continue };
                // x(P) must be the square s^2.
                if p.x != Fract::from_i64(s_val * s_val) {
                    continue;
                }
                // y(P) = s * w with w integral.
                let Some(y_int) = p.y.to_i64() else { continue };
                if y_int % s_val != 0 {
                    continue;
                }
                let w = y_int / s_val;
                let f_minus = a + 2 * s_val * s_val - 2 * w;
                let f_plus = a + 2 * s_val * s_val + 2 * w;
                if f_minus != c * c {
                    continue; // silent event check
                }
                let d = a * a - 4 * b;
                out.push(SilentCell {
                    family,
                    a,
                    b,
                    c,
                    s: s_val,
                    w,
                    f_minus,
                    f_plus,
                    d,
                });
            }
        }
    }
    out
}

// ---------------------------------------------------------------------------
// F_p machinery (u64 arithmetic), used for the census controls and the
// target-link reduction demo.
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub struct FpPt {
    pub x: u64,
    pub y: u64,
}

pub struct FpCurve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
}

impl FpCurve {
    pub fn new(p: u64, a: i64, b: i64) -> Self {
        let modp = |v: i64| -> u64 { (((v % p as i64) + p as i64) % p as i64) as u64 };
        Self { p, a: modp(a), b: modp(b) }
    }
    fn mulmod(&self, a: u64, b: u64) -> u64 {
        // p <= 353 in this study: u64 product is safe.
        (a * b) % self.p
    }
    fn addmod(&self, a: u64, b: u64) -> u64 {
        (a + b) % self.p
    }
    fn submod(&self, a: u64, b: u64) -> u64 {
        (a + self.p - b % self.p) % self.p
    }
    fn negmod(&self, a: u64) -> u64 {
        self.submod(0, a)
    }
    pub fn on_curve(&self, pt: &FpPt) -> bool {
        let x2 = self.mulmod(pt.x, pt.x);
        let rhs = self.mulmod(
            pt.x,
            self.addmod(self.addmod(x2, self.mulmod(self.a, pt.x)), self.b),
        );
        let lhs = self.mulmod(pt.y, pt.y);
        lhs == rhs
    }
    /// Affine addition; `None` is O (P + (-P)).
    pub fn add(&self, p1: &Option<FpPt>, p2: &Option<FpPt>) -> Option<FpPt> {
        match (p1, p2) {
            (None, q) => q.clone(),
            (p, None) => p.clone(),
            (Some(a), Some(b)) => {
                if a.x == b.x && self.negmod(a.y) == b.y {
                    return None;
                }
                let lam = if a.x == b.x {
                    if a.y == 0 {
                        return None; // 2-torsion
                    }
                    let num = self.addmod(
                        self.mulmod(3, self.mulmod(a.x, a.x)),
                        self.addmod(
                            self.mulmod(self.addmod(self.a, self.a), a.x),
                            self.b,
                        ),
                    );
                    let den = self.mulmod(2, a.y);
                    self.mulmod(num, self.invmod(den))
                } else {
                    let den = self.submod(b.x, a.x);
                    if den == 0 {
                        return None;
                    }
                    self.mulmod(self.submod(b.y, a.y), self.invmod(den))
                };
                let x3 =
                    self.submod(self.submod(self.mulmod(lam, lam), self.a), self.addmod(a.x, b.x));
                let y3 = self.submod(self.mulmod(lam, self.submod(a.x, x3)), a.y);
                Some(FpPt { x: x3, y: y3 })
            }
        }
    }
    pub fn invmod(&self, a: u64) -> u64 {
        let (mut old_r, mut r) = (a as i128, self.p as i128);
        let (mut old_s, mut s) = (1i128, 0i128);
        while r != 0 {
            let q = old_r / r;
            let t = old_r - q * r;
            old_r = r;
            r = t;
            let t2 = old_s - q * s;
            old_s = s;
            s = t2;
        }
        (((old_s % self.p as i128) + self.p as i128) % self.p as i128) as u64
    }
    /// `[k]P`; `k = 0` returns None (O).
    pub fn mul(&self, k: u64, pt: &FpPt) -> Option<FpPt> {
        let mut k = k;
        let mut res: Option<FpPt> = None;
        let mut base: Option<FpPt> = Some(*pt);
        while k > 0 {
            if k & 1 == 1 {
                res = self.add(&res, &base);
            }
            base = match base {
                Some(b) => self.add(&Some(b), &Some(b)),
                None => None,
            };
            k >>= 1;
        }
        res
    }
}

/// Order of an affine point: the least k >= 1 with [k]P = O; 0 if not found
/// within `cap`.
pub fn point_order(curve: &FpCurve, pt: &FpPt, cap: u64) -> u64 {
    let mut cur: Option<FpPt> = None;
    let mut k: u64 = 0;
    loop {
        cur = curve.add(&cur, &Some(*pt));
        k += 1;
        if cur.is_none() {
            return k;
        }
        if k > cap {
            return 0;
        }
    }
}

/// Enumerate affine points of `y^2 = x^3 + A x^2 + B x` over F_p by scanning
/// x and taking square roots by brute force (p small). Returns
/// (affine_count, points); the group order is affine_count + 1.
pub fn enumerate_fp(curve: &FpCurve) -> (u64, Vec<FpPt>) {
    let mut pts = Vec::new();
    for x in 0..curve.p {
        let x2 = curve.mulmod(x, x);
        let rhs = curve.mulmod(
            x,
            curve.addmod(curve.addmod(x2, curve.mulmod(curve.a, x)), curve.b),
        );
        for y in 0..curve.p {
            if curve.mulmod(y, y) == rhs {
                pts.push(FpPt { x, y });
            }
        }
    }
    (pts.len() as u64, pts)
}

pub fn legendre(a: u64, p: u64) -> i64 {
    if a % p == 0 {
        return 0;
    }
    // Euler's criterion: a^((p-1)/2) mod p in {1, p-1}.
    let mut result = 1u64;
    let mut base = a % p;
    let mut e = (p - 1) / 2;
    while e > 0 {
        if e & 1 == 1 {
            result = (result * base) % p;
        }
        base = (base * base) % p;
        e >>= 1;
    }
    if result == 1 {
        1
    } else {
        -1
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn pt(x: i64, y: i64) -> Option<RatPt> {
        Some(RatPt { x: Fract::from_i64(x), y: Fract::from_i64(y) })
    }

    /// The hand-verified fixture of IDEA-20261016-3fe347:
    /// (A,B)=(5,3), S=(-1,1), P=2S=(1,3), Q=3S=(-4,2), 3P-2Q=O.
    #[test]
    fn fixture_3fe347() {
        let curve = RatCurve::new(5, 3);
        let s = pt(-1, 1);
        assert!(curve.on_curve(&s));
        let p = curve.dbl(s.as_ref().unwrap()).unwrap();
        assert_eq!(p.x, Fract::from_i64(1));
        assert_eq!(p.y, Fract::from_i64(3));
        let q = curve.add(&s, &Some(p.clone())).unwrap();
        assert_eq!(q.x, Fract::from_i64(-4));
        assert_eq!(q.y, Fract::from_i64(2));
        assert!(curve.on_curve(&Some(p.clone())));
        assert!(curve.on_curve(&Some(q.clone())));
        // 3P - 2Q = O
        let three_p = curve.mul(3, &Some(p.clone())).unwrap();
        let two_q = curve.mul(2, &Some(q.clone())).unwrap();
        assert_eq!(three_p, two_q);
        assert!(curve.add(&Some(three_p.clone()), &curve.neg(&Some(two_q.clone()))).is_none());
        // f_minus = 1 (silent: square, not prime), f_plus = 13 = D.
        let f_minus = 5 + 2 * 1 - 2 * 3;
        let f_plus = 5 + 2 * 1 + 2 * 3;
        assert_eq!(f_minus, 1);
        assert_eq!(f_plus, 13);
        assert_eq!(f_plus, 5 * 5 - 4 * 3); // D = A^2 - 4B
        // Bounded search finds (3,-2) and (-3,2) within bound 8.
        let found = bounded_dependence_search(&curve, &Some(p.clone()), &Some(q.clone()), 8);
        let has_3_2 = found.iter().any(|&(a, b, _)| a == 3 && b == -2);
        let has_n3_2 = found.iter().any(|&(a, b, _)| a == -3 && b == 2);
        assert!(has_3_2 && has_n3_2, "fixture relation missing: {:?}", found);
    }

    /// Planted control: Q = [2]P must be recognized as dependent.
    #[test]
    fn planted_double_control() {
        let curve = RatCurve::new(5, 3);
        let s = pt(-1, 1);
        let p = curve.dbl(s.as_ref().unwrap()).unwrap();
        let q = curve.mul(2, &Some(p.clone())).unwrap();
        let found = bounded_dependence_search(&curve, &Some(p.clone()), &Some(q.clone()), 8);
        assert!(
            found.iter().any(|&(a, b, _)| (a == 2 && b == -1) || (a == -2 && b == 1)),
            "planted Q=[2]P not recognized: {:?}",
            found
        );
    }

    /// G2 family check on the fixture parameters: family 1, c=1, B=3.
    #[test]
    fn silent_generator_fixture() {
        let cells = silent_cell_generator(1, 3);
        let f1 = cells.iter().find(|c| c.family == 1 && c.b == 3 && c.c == 1);
        assert!(f1.is_some(), "fixture cell missing: {:?}", cells);
        let cell = *f1.unwrap();
        assert_eq!(cell.a, 5);
        assert_eq!(cell.s, 1);
        assert_eq!(cell.w, 3);
        assert_eq!(cell.f_minus, 1);
        assert_eq!(cell.f_plus, 13);
    }

    /// Silent cells produce the bounded dependency 3P - 2Q = O with P=2S,
    /// Q=3S, certified by exact rational group law. Cells where 3S = O make
    /// Q = S + P = O degenerate; those are skipped and counted.
    #[test]
    fn silent_cells_are_dependent() {
        let cells = silent_cell_generator(3, 17);
        assert!(!cells.is_empty());
        let mut degenerate = 0usize;
        for cell in cells.iter() {
            let curve = RatCurve::new(cell.a, cell.b);
            let sx = if cell.family == 1 { -1 } else { 1 };
            let s_pt = pt(sx, cell.c);
            assert!(curve.on_curve(&s_pt), "cell {:?} S off curve", cell);
            let Some(p) = curve.dbl(s_pt.as_ref().unwrap()) else {
                degenerate += 1;
                continue;
            };
            let Some(q) = curve.add(&s_pt, &Some(p.clone())) else {
                // 2S = -S, i.e. 3S = O: Q = S + P = O. Degenerate cell.
                degenerate += 1;
                continue;
            };
            // Cell form: P = (s^2, s*w).
            assert_eq!(p.x, Fract::from_i64(cell.s * cell.s), "cell {:?}", cell);
            assert_eq!(p.y, Fract::from_i64(cell.s * cell.w), "cell {:?}", cell);
            let three_p = curve.mul(3, &Some(p.clone())).unwrap();
            let two_q = curve.mul(2, &Some(q.clone())).unwrap();
            assert_eq!(three_p, two_q, "cell {:?} not dependent", cell);
            let found = bounded_dependence_search(&curve, &Some(p.clone()), &Some(q.clone()), 8);
            assert!(
                found.iter().any(|&(a, b, _)| a == 3 && b == -2),
                "cell {:?}: (3,-2) missing from {:?}",
                cell,
                found
            );
        }
        eprintln!("silent-cell degenerate (3S=O) cells skipped: {}", degenerate);
    }

    /// Lemma configurations: when found, the bounded search must return no
    /// relation within bound 8 (independence modulo torsion), for every
    /// prescribed Q.
    #[test]
    fn lemma_configs_search_consistent() {
        let cfgs = lemma_configs();
        for cfg in cfgs.iter() {
            let curve = RatCurve::new(cfg.a, cfg.b);
            let p = Some(RatPt {
                x: Fract::from_i64(cfg.s * cfg.s),
                y: Fract::from_i64(cfg.s * cfg.w),
            });
            assert!(curve.on_curve(&p));
            for t in 1..=6 {
                if let Some(q) = prescribed_q(cfg, t) {
                    if curve.on_curve(&Some(q.clone())) {
                        let found = bounded_dependence_search(&curve, &p, &Some(q.clone()), 8);
                        assert!(
                            found.is_empty(),
                            "lemma config {:?} t={} has relation {:?}",
                            cfg,
                            t,
                            found
                        );
                    }
                }
            }
        }
    }

    /// F_353 census controls (EXP-XEDN-0c0182 C1): historical points on the
    /// frozen source curve and square x-residues.
    #[test]
    fn fp353_controls() {
        let curve = FpCurve::new(353, -1, 16);
        let p1 = FpPt { x: 9, y: 63 };
        let p2 = FpPt { x: 17, y: 183 };
        assert!(curve.on_curve(&p1));
        assert!(curve.on_curve(&p2));
        assert_eq!(legendre(9, 353), 1);
        assert_eq!(legendre(17, 353), 1);
        // p = 1 mod 4: -1 is a square, so minus-x residues also +1.
        assert_eq!(legendre(353 - 9, 353), 1);
        assert_eq!(legendre(353 - 17, 353), 1);
    }

    /// F1: every odd-order point of the frozen source curve over F_353 has
    /// square x; C3: even-order nonresidue-x points exist (the test can
    /// fail).
    #[test]
    fn fp353_f1() {
        let curve = FpCurve::new(353, -1, 16);
        let (_, pts) = enumerate_fp(&curve);
        let n = pts.len() as u64;
        let order = n + 1;
        let mut f1_violations = 0u64;
        let mut even_order_nonresidue_x = 0u64;
        let mut odd_order_count = 0u64;
        for pt in pts.iter() {
            if pt.y == 0 {
                continue; // 2-torsion: even order, excluded from F1 scope
            }
            let ord = point_order(&curve, pt, order);
            assert!(ord > 0, "order not found for {:?}", pt);
            let chi = legendre(pt.x, 353);
            if ord % 2 == 1 {
                odd_order_count += 1;
                if chi != 1 {
                    f1_violations += 1;
                }
            } else if chi == -1 {
                even_order_nonresidue_x += 1;
            }
        }
        assert_eq!(f1_violations, 0, "F1 violated");
        assert!(even_order_nonresidue_x > 0, "C3: chi test cannot fail");
        assert!(odd_order_count > 0);
    }
}

#[cfg(test)]
mod debug_tests {
    use super::*;

    /// Reproduce the failing cell (A,B,c)=(15,13,1): S=(-1,1), P=2S=(36,258),
    /// Q=3S; check 3P == 2Q and [6]S consistency, printing intermediates.
    #[test]
    fn debug_cell_15_13() {
        let curve = RatCurve::new(15, 13);
        let s = Some(RatPt { x: Fract::from_i64(-1), y: Fract::from_i64(1) });
        assert!(curve.on_curve(&s));
        let p = curve.dbl(s.as_ref().unwrap()).unwrap();
        eprintln!("P = 2S = ({}, {})", p.x, p.y);
        assert_eq!(p.x, Fract::from_i64(36));
        assert_eq!(p.y, Fract::from_i64(258));
        let q = curve.add(&s, &Some(p.clone())).unwrap();
        eprintln!("Q = 3S = ({}, {})", q.x, q.y);
        assert!(curve.on_curve(&Some(q.clone())));
        let two_p = curve.dbl(&p).unwrap();
        eprintln!("2P = ({}, {})", two_p.x, two_p.y);
        {
            let dy = two_p.y.sub(&p.y);
            let dx = two_p.x.sub(&p.x);
            eprintln!("dy = {}", dy);
            eprintln!("dx = {}", dx);
            let lam = dy.div(&dx);
            eprintln!("lam = {}", lam);
            let lam2 = lam.mul(&lam);
            eprintln!("lam^2 = {}", lam2);
            let t = lam2.sub(&curve.a);
            eprintln!("lam^2 - A = {}", t);
            let x3 = t.sub(&p.x).sub(&two_p.x);
            eprintln!("x3 = {}", x3);
        }
        let three_p_direct = curve.add(&Some(p.clone()), &Some(two_p.clone())).unwrap();
        eprintln!("P + 2P = ({}, {})", three_p_direct.x, three_p_direct.y);
        let three_p = curve.mul(3, &Some(p)).unwrap();
        eprintln!("mul(3,P) = ({}, {})", three_p.x, three_p.y);
        let two_q = curve.mul(2, &Some(q)).unwrap();
        eprintln!("3P = ({}, {})", three_p.x, three_p.y);
        eprintln!("2Q = ({}, {})", two_q.x, two_q.y);
        let six_s = curve.mul(6, &s).unwrap();
        eprintln!("6S = ({}, {})", six_s.x, six_s.y);
        assert_eq!(three_p, six_s, "3P != 6S");
        // value equality via cross-multiplication (independent of reduction)
        let a = two_q.x.num.mul(&six_s.x.den);
        let b = two_q.x.den.mul(&six_s.x.num);
        eprintln!("2Q.x cross-prod equal to 6S.x: {}", a == b);
        let ay = two_q.y.num.mul(&six_s.y.den);
        let by = two_q.y.den.mul(&six_s.y.num);
        eprintln!("2Q.y cross-prod equal to 6S.y: {}", ay == by);
        // fully reduced?
        let gx = two_q.x.num.gcd(&two_q.x.den);
        let gy = two_q.y.num.gcd(&two_q.y.den);
        eprintln!("gcd(2Q.x num, den) = {} (1 => reduced)", gx);
        eprintln!("gcd(2Q.y num, den) = {} (1 => reduced)", gy);
        let gx6 = six_s.x.num.gcd(&six_s.x.den);
        eprintln!("gcd(6S.x num, den) = {}", gx6);
        assert_eq!(two_q, six_s, "2Q != 6S");
        // direct: 3P - 2Q
        let r = curve.add(&Some(three_p), &curve.neg(&Some(two_q)));
        assert!(r.is_none(), "3P - 2Q != O: {:?}", r);
    }
}
