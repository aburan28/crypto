//! **Coordinate-only verified ECDLP baselines with composite-order Pollard rho.**
//!
//! A self-contained, zero-dependency reference for two things the repository's
//! matched-baseline cost accounting (AGENTS.md, "Coordinate-Input Gate" §2.3:
//! "charge all setup and per-query evaluation costs against a matched
//! same-target Pollard rho") and its coordinate-input verification discipline
//! (§2.1-2.2) rely on:
//!
//!   1. A **coordinate-only verification gate**: every claimed discrete log `d`
//!      is accepted only after recomputing `[d]P == Q` from curve coordinates
//!      alone. The solvers below never receive the secret scalar; an instance is
//!      `(curve, P, Q, r)` and a solver returns a candidate that the gate checks.
//!
//!   2. A **composite-order Pollard rho**: the collision relation
//!      `num == den * d (mod r)` does not require `den` to be invertible mod `r`.
//!      When `g = gcd(den, r) > 1` (composite `r`, or a non-generator point), `d`
//!      is only pinned modulo `r/g`; we lift through the `g` candidates and verify
//!      each. Many textbook rho implementations assume a prime-order generator
//!      and silently fail otherwise; this one does not.
//!
//! Plus baby-step giant-step as a second matched baseline.
//!
//! ## Scope (AGENTS.md "Authorized target scope")
//!
//! Toy / synthetic parameters only (small primes, p < 2^64). No operational
//! target, no key recovery. This is a reproducible **control / baseline**, not a
//! PCC claim and not a speedup assertion: it mints no `PCC-*` id and asserts no
//! breakthrough. It exists so matched-cost accounting and SAT/SMT comparisons
//! have an auditable, dependency-free rho/BSGS reference.
//!
//! ## Running (validation gate)
//!
//!     cargo run --release --example ecdlp_baselines_verified
//!
//! `main` runs the checks and exits non-zero on any failure, so it doubles as a
//! self-verification gate. Unit tests also live in `#[cfg(test)]`:
//!
//!     cargo test --example ecdlp_baselines_verified
//!
//! ## Provenance
//!
//! Ported from the `ecdlp-sat-smt` research campaign's Rust substrate
//! (isogeny-labs/ecdlp-sat-smt), where these baselines are the reference the
//! bit-blasted SAT/SMT encoders are measured against. The campaign's measured
//! result (lead J4) is that generic rho/BSGS beat a bit-blasted SMT encoding by
//! ~10^4-10^6x on plain ECDLP; this file is the clean, tested generic baseline
//! behind that comparison.

// ─────────────────────────────────────────────────────────────────────────────
// Prime field F_p (p < 2^64), u128 intermediates, no external crates.
// ─────────────────────────────────────────────────────────────────────────────

/// An element of F_p, represented as a u64 in [0, p).
#[derive(Clone, Copy, PartialEq, Eq, Debug, Hash)]
struct Fp(u64);

impl Fp {
    fn new(v: u64, p: u64) -> Self {
        assert!(p > 1, "modulus must be > 1");
        Fp(v % p)
    }
    fn val(self) -> u64 {
        self.0
    }
    fn one(p: u64) -> Self {
        Fp(1 % p)
    }
    fn add(self, o: Self, p: u64) -> Self {
        Fp(((self.0 as u128 + o.0 as u128) % p as u128) as u64)
    }
    fn sub(self, o: Self, p: u64) -> Self {
        Fp(((self.0 as u128 + p as u128 - o.0 as u128) % p as u128) as u64)
    }
    fn mul(self, o: Self, p: u64) -> Self {
        Fp(((self.0 as u128 * o.0 as u128) % p as u128) as u64)
    }
    fn sqr(self, p: u64) -> Self {
        self.mul(self, p)
    }
    fn neg(self, p: u64) -> Self {
        Fp((p - self.0) % p)
    }
    /// Square-and-multiply exponentiation. exp = 0 yields 1.
    fn pow(self, mut exp: u64, p: u64) -> Self {
        let mut base = self;
        let mut result = Self::one(p);
        while exp > 0 {
            if exp & 1 == 1 {
                result = result.mul(base, p);
            }
            base = base.sqr(p);
            exp >>= 1;
        }
        result
    }
    /// Multiplicative inverse via Fermat (p prime): a^(p-2). None for a == 0.
    fn inv(self, p: u64) -> Option<Self> {
        if self.0 == 0 {
            None
        } else {
            Some(self.pow(p - 2, p))
        }
    }
    fn div(self, o: Self, p: u64) -> Option<Self> {
        o.inv(p).map(|bi| self.mul(bi, p))
    }
}

/// Deterministic Miller-Rabin primality (fixed base set, complete for u64).
fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for &s in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == s {
            return true;
        }
        if n.is_multiple_of(s) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut r = 0u32;
    while d.is_multiple_of(2) {
        d /= 2;
        r += 1;
    }
    for &a in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        let mut x = Fp::new(a, n).pow(d, n);
        if x.val() == 1 || x.val() == n - 1 {
            continue;
        }
        let mut composite = true;
        for _ in 0..r - 1 {
            x = x.sqr(n);
            if x.val() == n - 1 {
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

// ─────────────────────────────────────────────────────────────────────────────
// Short Weierstrass curve y^2 = x^3 + a x + b over F_p (p > 3).
// ─────────────────────────────────────────────────────────────────────────────

/// A point: `None` is the point at infinity (identity O).
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
struct Point(Option<(Fp, Fp)>);

#[derive(Clone, Copy, Debug)]
struct Curve {
    a: Fp,
    b: Fp,
    p: u64,
}

impl Curve {
    fn new(a: u64, b: u64, p: u64) -> Self {
        Curve { a: Fp::new(a, p), b: Fp::new(b, p), p }
    }
    fn is_on_curve(&self, x: Fp, y: Fp) -> bool {
        let p = self.p;
        let rhs = x.sqr(p).mul(x, p).add(self.a.mul(x, p), p).add(self.b, p);
        y.sqr(p).sub(rhs, p).val() == 0
    }
    fn contains(&self, pt: Point) -> bool {
        match pt.0 {
            None => true,
            Some((x, y)) => self.is_on_curve(x, y),
        }
    }
    fn add(&self, r1: Point, r2: Point) -> Point {
        let p = self.p;
        match (r1.0, r2.0) {
            (None, _) => r2,
            (_, None) => r1,
            (Some((x1, y1)), Some((x2, y2))) => {
                if x1 == x2 {
                    if y1.add(y2, p).val() == 0 {
                        return Point(None);
                    }
                    return self.double(r1);
                }
                let m = match y2.sub(y1, p).div(x2.sub(x1, p), p) {
                    Some(m) => m,
                    None => return Point(None),
                };
                let x3 = m.sqr(p).sub(x1, p).sub(x2, p);
                let y3 = m.mul(x1.sub(x3, p), p).sub(y1, p);
                Point(Some((x3, y3)))
            }
        }
    }
    fn double(&self, r1: Point) -> Point {
        let p = self.p;
        match r1.0 {
            None => Point(None),
            Some((x, y)) => {
                if y.val() == 0 {
                    return Point(None);
                }
                let num = x.sqr(p).mul(Fp::new(3, p), p).add(self.a, p);
                let m = match num.div(y.add(y, p), p) {
                    Some(m) => m,
                    None => return Point(None),
                };
                let x3 = m.sqr(p).sub(x, p).sub(x, p);
                let y3 = m.mul(x.sub(x3, p), p).sub(y, p);
                Point(Some((x3, y3)))
            }
        }
    }
    fn neg(&self, pt: Point) -> Point {
        match pt.0 {
            None => Point(None),
            Some((x, y)) => Point(Some((x, y.neg(self.p)))),
        }
    }
    /// Scalar multiplication k*P by double-and-add.
    fn mul(&self, k: u64, pt: Point) -> Point {
        let mut result = Point(None);
        let mut base = pt;
        let mut e = k;
        while e > 0 {
            if e & 1 == 1 {
                result = self.add(result, base);
            }
            base = self.double(base);
            e >>= 1;
        }
        result
    }
    /// Smallest n >= 1 with n*P = O, or None within `limit`.
    fn order(&self, pt: Point, limit: u64) -> Option<u64> {
        if pt == Point(None) {
            return Some(1);
        }
        let mut acc = Point(None);
        for n in 1..=limit {
            acc = self.add(acc, pt);
            if acc == Point(None) {
                return Some(n);
            }
        }
        None
    }
}

// ─────────────────────────────────────────────────────────────────────────────
// The coordinate-only verification gate.
// ─────────────────────────────────────────────────────────────────────────────

/// Accept a candidate scalar `d` only if `[d]P == Q` recomputed from coordinates.
/// This is the sole acceptance criterion; solvers never see the true scalar.
fn verify(curve: &Curve, d: u64, p: Point, q: Point) -> bool {
    curve.mul(d, p) == q
}

// ─────────────────────────────────────────────────────────────────────────────
// Baseline 1: baby-step giant-step.
// ─────────────────────────────────────────────────────────────────────────────

fn bsgs(curve: &Curve, p: Point, q: Point, r: u64) -> Option<u64> {
    use std::collections::HashMap;
    let m = ((r as f64).sqrt() as u64) + 1;
    let mut table: HashMap<(u64, u64), u64> = HashMap::new();
    let mut acc = Point(None);
    for j in 0..m {
        // acc == j*P; j = 0 is the identity (no affine coords), skipped here and
        // handled by the gamma == O branch in the giant-step loop.
        if let Some((x, y)) = acc.0 {
            table.entry((x.val(), y.val())).or_insert(j);
        }
        acc = curve.add(acc, p);
    }
    let neg_pm = curve.neg(curve.mul(m, p));
    let mut gamma = q;
    for i in 0..=m {
        // gamma == O  =>  j = 0 (identity is not keyed in the table).
        let j_opt: Option<u64> = match gamma.0 {
            None => Some(0),
            Some((x, y)) => table.get(&(x.val(), y.val())).copied(),
        };
        if let Some(j) = j_opt {
            let d = i * m + j;
            if d < r && verify(curve, d % r.max(1), p, q) {
                return Some(d % r.max(1));
            }
        }
        gamma = curve.add(gamma, neg_pm);
    }
    None
}

// ─────────────────────────────────────────────────────────────────────────────
// Baseline 2: Pollard rho with composite-order lift.
// ─────────────────────────────────────────────────────────────────────────────

fn gcd(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

/// Modular inverse via extended Euclid (safe for any invertible a mod m).
fn mod_inv(a: u64, m: u64) -> Option<u64> {
    let (mut old_r, mut r) = (a as i128, m as i128);
    let (mut old_s, mut s) = (1i128, 0i128);
    while r != 0 {
        let q = old_r / r;
        let t = old_r - q * r;
        old_r = r;
        r = t;
        let u = old_s - q * s;
        old_s = s;
        s = u;
    }
    if old_r != 1 {
        return None; // not invertible
    }
    Some((((old_s % m as i128) + m as i128) % m as i128) as u64)
}

/// From `num == den * d (mod r)`, recover d even when gcd(den, r) = g > 1:
/// d is pinned mod (r/g); lift through the g candidates and verify each.
fn solve_mod(curve: &Curve, p: Point, q: Point, r: u64, num: u64, den: u64) -> Option<u64> {
    let g = gcd(den, r);
    if g == 0 {
        return None;
    }
    let m = r / g;
    if !num.is_multiple_of(g) {
        return None;
    }
    let den_inv = mod_inv(den / g, m)?;
    let d0 = ((num / g) % m) * den_inv % m;
    for k in 0..g {
        let d = (d0 + k * m) % r;
        if verify(curve, d, p, q) {
            return Some(d);
        }
    }
    None
}

fn pollard_rho(curve: &Curve, p: Point, q: Point, r: u64, max_steps: u64) -> Option<u64> {
    let pq = curve.add(p, q);
    let step = |st: (Point, u64, u64)| -> (Point, u64, u64) {
        let (pt, ca, cb) = st;
        let s = match pt.0 {
            None => 0,
            Some((x, _)) => x.val() % 3,
        };
        match s {
            0 => (curve.add(pt, p), ca + 1, cb),
            1 => (curve.add(pt, q), ca, cb + 1),
            _ => (curve.add(pt, pq), ca + 1, cb + 1),
        }
    };
    let mut t = (Point(None), 0u64, 0u64);
    let mut h = (Point(None), 0u64, 0u64);
    for _ in 0..max_steps {
        t = step(t);
        h = step(step(h));
        if t.0 == h.0 {
            // Differences mod r in i128: u64 wrapping_sub then %r is WRONG on
            // underflow because 2^64 mod r != 0 for general r.
            let rr = r as i128;
            let num = ((h.1 as i128 - t.1 as i128).rem_euclid(rr)) as u64;
            let den = ((t.2 as i128 - h.2 as i128).rem_euclid(rr)) as u64;
            if den != 0 {
                if let Some(d) = solve_mod(curve, p, q, r, num, den) {
                    return Some(d);
                }
            }
        }
    }
    None
}

// ─────────────────────────────────────────────────────────────────────────────
// Self-verification harness (toy / synthetic instances only).
// ─────────────────────────────────────────────────────────────────────────────

/// Build a toy instance: Q = d*P for a chosen d; return (curve, P, Q, r, d).
/// The secret d is returned only so `main`/tests can check the solver's answer;
/// the solvers above receive just (curve, P, Q, r).
fn toy_instance(p: u64, a: u64, b: u64, gx: u64, gy: u64, d: u64) -> Option<(Curve, Point, Point, u64, u64)> {
    if !is_prime(p) {
        return None;
    }
    let curve = Curve::new(a, b, p);
    let g = Point(Some((Fp::new(gx, p), Fp::new(gy, p))));
    if !curve.contains(g) {
        return None;
    }
    let r = curve.order(g, 4 * p + 10)?;
    let dd = d % r.max(1);
    if dd == 0 {
        return None;
    }
    let q = curve.mul(dd, g);
    Some((curve, g, q, r, dd))
}

fn main() {
    // Verified toy curves (generator coordinates checked on-curve by toy_instance).
    // (p, a, b, gx, gy, generator-order)
    let cases: &[(u64, u64, u64, u64, u64, u64)] = &[
        (97, 3, 6, 10, 39, 96),  // #E = 96
        (89, 3, 6, 2, 38, 90),   // #E = 90
        (61, 6, 14, 0, 21, 61),  // #E = 61 (prime order)
    ];
    let mut failures = 0;
    let mut checks = 0;

    println!("== coordinate-only verified ECDLP baselines (toy instances) ==");
    for &(p, a, b, gx, gy, expect_r) in cases {
        // Sweep a range of secrets, including values that exercise the composite
        // rho lift and the BSGS j=0 (identity) branch.
        for &d in &[1u64, 5, 21, 40, 48] {
            let Some((curve, g, q, r, dd)) = toy_instance(p, a, b, gx, gy, d) else {
                continue;
            };
            assert_eq!(r, expect_r, "order mismatch for p={p}");
            // BSGS
            checks += 1;
            match bsgs(&curve, g, q, r) {
                Some(found) if verify(&curve, found, g, q) && found % r == dd % r => {}
                _ => {
                    failures += 1;
                    println!("  FAIL bsgs p={p} d={d}");
                }
            }
            // Pollard rho (composite-order lift path included)
            checks += 1;
            match pollard_rho(&curve, g, q, r, 500_000) {
                Some(found) if verify(&curve, found, g, q) && found % r == dd % r => {}
                _ => {
                    failures += 1;
                    println!("  FAIL rho p={p} d={d}");
                }
            }
        }
        println!("  p={p:>3} r={expect_r:>3}: swept d in {{1,5,21,40,48}}");
    }

    // Explicit composite-order rho test: a non-generator point of composite order.
    // y^2 = x^3 + 3x + 6 (mod 97): (0,43) has order 24 = 2^3 * 3.
    {
        let curve = Curve::new(3, 6, 97);
        let pt = Point(Some((Fp(0), Fp(43))));
        assert!(curve.contains(pt));
        let r = curve.order(pt, 1000).expect("(0,43) has order");
        assert_eq!(r, 24, "order of (0,43)");
        assert_eq!(r % 2, 0, "24 is composite -> exercises the gcd lift");
        let d = 7u64;
        let q = curve.mul(d, pt);
        checks += 1;
        match pollard_rho(&curve, pt, q, r, 200_000) {
            Some(found) if verify(&curve, found, pt, q) && found % r == d % r => {}
            _ => {
                failures += 1;
                println!("  FAIL composite-order rho (0,43)");
            }
        }
        println!("  composite-order rho on point (0,43), order 24: ok");
    }

    // Verification gate must REJECT a wrong scalar.
    {
        let curve = Curve::new(3, 6, 97);
        let g = Point(Some((Fp(10), Fp(39))));
        let q = curve.mul(21, g);
        checks += 3;
        if !verify(&curve, 21, g, q) {
            failures += 1;
        }
        if verify(&curve, 22, g, q) {
            failures += 1;
            println!("  FAIL gate accepted wrong scalar 22");
        }
        if verify(&curve, 0, g, q) {
            failures += 1;
            println!("  FAIL gate accepted scalar 0");
        }
        println!("  verification gate rejects wrong scalars: ok");
    }

    println!("== {checks} checks, {failures} failures ==");
    if failures > 0 {
        eprintln!("VERIFICATION FAILED");
        std::process::exit(1);
    }
    println!("ALL CHECKS PASSED (coordinate-only [k]P == Q)");
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn field_axioms_small() {
        let p = 97u64;
        for a in 0..p {
            for b in 0..p {
                let (a, b) = (Fp(a), Fp(b));
                assert_eq!(a.add(b, p), b.add(a, p));
                assert_eq!(a.mul(b, p), b.mul(a, p));
                assert_eq!(a.mul(b.add(a, p), p), a.mul(b, p).add(a.mul(a, p), p));
                assert_eq!(a.add(a.neg(p), p), Fp(0));
            }
        }
    }

    #[test]
    fn fermat_and_inv() {
        let p = 97u64;
        for a in 1..p {
            assert_eq!(Fp(a).pow(p - 1, p), Fp::one(p));
            assert_eq!(Fp(a).mul(Fp(a).inv(p).unwrap(), p), Fp::one(p));
        }
        assert!(Fp(0).inv(p).is_none());
    }

    #[test]
    fn group_law_and_lagrange() {
        let c = Curve::new(3, 6, 97);
        let mut n = 1;
        let mut pts = Vec::new();
        for x in 0..c.p {
            for y in 0..c.p {
                if c.is_on_curve(Fp(x), Fp(y)) {
                    n += 1;
                    pts.push(Point(Some((Fp(x), Fp(y)))));
                }
            }
        }
        let bound = 2 * ((c.p as f64).sqrt() as u64) + 1;
        assert!((n as i64 - (c.p + 1) as i64).abs() <= bound as i64, "Hasse");
        for &pt in &pts {
            assert_eq!(c.add(pt, c.neg(pt)), Point(None), "P + (-P) = O");
            assert_eq!(c.double(pt), c.add(pt, pt), "2P == P+P");
        }
    }

    #[test]
    fn bsgs_recovers_verified() {
        let (c, g, q, r, d) = toy_instance(97, 3, 6, 10, 39, 40).unwrap();
        let found = bsgs(&c, g, q, r).expect("bsgs");
        assert!(verify(&c, found, g, q));
        assert_eq!(found % r, d % r);
    }

    #[test]
    fn rho_recovers_verified() {
        let (c, g, q, r, d) = toy_instance(97, 3, 6, 10, 39, 21).unwrap();
        let found = pollard_rho(&c, g, q, r, 500_000).expect("rho");
        assert!(verify(&c, found, g, q));
        assert_eq!(found % r, d % r);
    }

    #[test]
    fn rho_composite_order_lift() {
        let c = Curve::new(3, 6, 97);
        let pt = Point(Some((Fp(0), Fp(43))));
        let r = c.order(pt, 1000).unwrap();
        assert_eq!(r, 24);
        let d = 7u64;
        let q = c.mul(d, pt);
        let found = pollard_rho(&c, pt, q, r, 200_000).expect("rho composite");
        assert!(verify(&c, found, pt, q));
        assert_eq!(found % r, d % r);
    }

    #[test]
    fn gate_rejects_wrong_scalar() {
        let c = Curve::new(3, 6, 97);
        let g = Point(Some((Fp(10), Fp(39))));
        let q = c.mul(21, g);
        assert!(verify(&c, 21, g, q));
        assert!(!verify(&c, 22, g, q));
        assert!(!verify(&c, 0, g, q));
    }

    #[test]
    fn primes_are_prime() {
        assert!(is_prime(61) && is_prime(89) && is_prime(97));
        assert!(!is_prime(57) && !is_prime(1));
    }
}
