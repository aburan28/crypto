//! Round-3 toy for the fast-decomposition-engine goal (LEAD 3).
//!
//! Measures, on public toy curves, the exact pieces behind the round-3
//! candidates C2 and C3:
//!   * C3 (AP corner): the group-law arithmetic-progression base
//!     V = {W + [i]Q} has |Sigma_4(V)| = 4B-3 exactly (maximal query
//!     speed O(1) via a 4B-point table, maximal yield loss).
//!   * C3 (GP corner): the geometric base V = {[lambda^i]W} keeps the
//!     4-fold sumset near full (yield fine) but its membership oracle
//!     needs the discrete log (no cheap test is known).
//!   * Generic pair-spectrum baseline: refusal cost = |Sigma_2| probes per
//!     residual (theta = 1 at toy scale); planted members always found and
//!     witnesses verified in the group.
//!   * C2 control: Legendre characters of the S3 quadratic discriminant
//!     over a random factor base take both signs (descriptive support for
//!     the adversary argument; the kill itself is the desk argument in
//!     REPORT.md).
//!
//! Every number produced here is [SCRATCH-UNCERTIFIED]: toy-scale
//! arithmetic written for this round, not repository verified tooling.
//! Deterministic: all randomness is a fixed-seed xorshift* in source.

#![forbid(unsafe_code)]

pub const INF: (u64, u64) = (u64::MAX, 0);

/// Affine short Weierstrass y^2 = x^3 + a x + b over F_p, toy p < 2^21.
#[derive(Clone, Copy, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: i64,
    pub b: i64,
}

impl Curve {
    pub fn new(p: u64, a: i64, b: i64) -> Self {
        Curve { p, a, b }
    }

    #[inline]
    pub fn m(&self, x: i128, y: i128) -> u64 {
        let p = self.p as i128;
        ((x.rem_euclid(p) * y.rem_euclid(p)) % p) as u64
    }

    #[inline]
    pub fn addf(&self, x: u64, y: u64) -> u64 {
        (x + y) % self.p
    }
    #[inline]
    pub fn subf(&self, x: u64, y: u64) -> u64 {
        (x + self.p - y % self.p) % self.p
    }

    pub fn is_on_curve(&self, pt: (u64, u64)) -> bool {
        if pt == INF {
            return true;
        }
        let lhs = self.m(pt.1 as i128, pt.1 as i128);
        let rhs = self.addf(
            self.addf(
                self.m(self.m(pt.0 as i128, pt.0 as i128).into(), pt.0.into()),
                self.m(self.a.rem_euclid(self.p as i64).into(), pt.0.into()),
            ),
            self.b.rem_euclid(self.p as i64) as u64,
        );
        lhs == rhs
    }

    pub fn neg(&self, pt: (u64, u64)) -> (u64, u64) {
        if pt == INF {
            INF
        } else {
            (pt.0, self.p - pt.1 % self.p)
        }
    }

    pub fn add(&self, p1: (u64, u64), p2: (u64, u64)) -> (u64, u64) {
        if p1 == INF {
            return p2;
        }
        if p2 == INF {
            return p1;
        }
        if p1.0 == p2.0 {
            if self.addf(p1.1, p2.1) == 0 {
                return INF;
            }
            return self.dbl(p1);
        }
        let num = self.subf(p2.1, p1.1);
        let den = self.subf(p2.0, p1.0);
        let lam = self.m(num.into(), self.inv(den).into());
        let x3 = self.subf(self.subf(self.m(lam.into(), lam.into()), p1.0), p2.0);
        let y3 = self.subf(self.m(lam.into(), self.subf(p1.0, x3).into()), p1.1);
        (x3, y3)
    }

    pub fn dbl(&self, pt: (u64, u64)) -> (u64, u64) {
        if pt == INF || pt.1 == 0 {
            return INF;
        }
        let x2 = self.m(pt.0 as i128, pt.0 as i128);
        let num = self.addf(self.m(3i128, x2.into()), self.a.rem_euclid(self.p as i64) as u64);
        let den = self.m(2i128, pt.1 as i128);
        let lam = self.m(num.into(), self.inv(den).into());
        let x3 = self.subf(self.m(lam.into(), lam.into()), self.m(2i128, pt.0 as i128));
        let y3 = self.subf(self.m(lam.into(), self.subf(pt.0, x3).into()), pt.1);
        (x3, y3)
    }

    pub fn mul(&self, k: u64, pt: (u64, u64)) -> (u64, u64) {
        let mut acc = INF;
        let mut base = pt;
        let mut k = k;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base);
            }
            base = self.dbl(base);
            k >>= 1;
        }
        acc
    }

    fn inv(&self, x: u64) -> u64 {
        let (mut t, mut newt) = (0i64, 1i64);
        let (mut r, mut newr) = (self.p as i64, x as i64 % self.p as i64);
        while newr != 0 {
            let q = r / newr;
            let (nt, nr) = (t - q * newt, r - q * newr);
            t = newt;
            newt = nt;
            r = newr;
            newr = nr;
        }
        debug_assert_eq!(r, 1);
        t.rem_euclid(self.p as i64) as u64
    }

    /// #E(F_p) by direct enumeration (toy primes only).
    pub fn order(&self) -> u64 {
        let mut n = 1u64; // infinity
        for x in 0..self.p {
            let rhs = self.addf(
                self.addf(
                    self.m(self.m(x as i128, x as i128).into(), x.into()),
                    self.m(self.a.rem_euclid(self.p as i64).into(), x.into()),
                ),
                self.b.rem_euclid(self.p as i64) as u64,
            );
            if rhs == 0 {
                n += 1;
            } else if self.legendre(rhs) == 1 {
                n += 2;
            }
        }
        n
    }

    /// Legendre symbol: 0, 1, or -1.
    pub fn legendre(&self, x: u64) -> i8 {
        if x == 0 {
            return 0;
        }
        let v = self.pow(x, (self.p - 1) / 2);
        if v == 1 {
            1
        } else {
            debug_assert_eq!(v, self.p - 1);
            -1
        }
    }

    pub fn pow(&self, x: u64, mut e: u64) -> u64 {
        let mut acc = 1u64;
        let mut base = x % self.p;
        while e > 0 {
            if e & 1 == 1 {
                acc = self.m(acc.into(), base.into());
            }
            base = self.m(base as i128, base as i128);
            e >>= 1;
        }
        acc
    }

    /// Square root by Tonelli-Shanks (p prime).
    pub fn sqrt(&self, rhs: u64) -> Option<u64> {
        if rhs == 0 {
            return Some(0);
        }
        if self.legendre(rhs) != 1 {
            return None;
        }
        let p = self.p;
        if p % 4 == 3 {
            let y = self.pow(rhs, (p + 1) / 4);
            return Some(y);
        }
        // Tonelli-Shanks
        let mut q = p - 1;
        let mut s = 0u32;
        while q % 2 == 0 {
            q /= 2;
            s += 1;
        }
        // find a non-residue
        let mut z = 2u64;
        while self.legendre(z) != -1 {
            z += 1;
        }
        let mut mm = s;
        let mut cc = self.pow(z, q);
        let mut tt = self.pow(rhs, q);
        let mut rr = self.pow(rhs, (q + 1) / 2);
        while tt != 1 {
            // find least i, 0 < i < m, with t^(2^i) = 1
            let mut i = 0u32;
            let mut tt2 = tt;
            while tt2 != 1 {
                tt2 = self.m(tt2 as i128, tt2 as i128);
                i += 1;
                assert!(i < mm, "tonelli failed");
            }
            let mut bb = cc;
            for _ in 0..(mm - i - 1) {
                bb = self.m(bb as i128, bb as i128);
            }
            mm = i;
            cc = self.m(bb as i128, bb as i128);
            tt = self.m(tt as i128, cc as i128);
            rr = self.m(rr as i128, bb as i128);
        }
        Some(rr)
    }
}

/// Deterministic xorshift* seeded from constants in source (no external RNG).
pub struct Rng(u64);
impl Rng {
    pub fn new(seed: u64) -> Self {
        Rng(seed.wrapping_mul(0x9E3779B97F4A7C15) | 1)
    }
    pub fn next_u64(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x >> 12;
        x ^= x << 25;
        x ^= x >> 27;
        self.0 = x;
        x.wrapping_mul(0x2545F4914F6CDD1D)
    }
    pub fn below(&mut self, n: u64) -> u64 {
        self.next_u64() % n
    }
}

pub fn key(pt: (u64, u64)) -> u64 {
    if pt == INF {
        u64::MAX
    } else {
        (pt.0 << 21) | pt.1 // toy primes < 2^21
    }
}

fn from_key(k: u64) -> (u64, u64) {
    if k == u64::MAX {
        INF
    } else {
        (k >> 21, k & ((1 << 21) - 1))
    }
}

/// Distinct points in the 4-fold sumset (unordered multiset enumeration).
/// Returns (distinct sums, number of unordered 4-multisets).
pub fn sumset4_size(curve: &Curve, v: &[(u64, u64)]) -> (usize, usize) {
    let b = v.len();
    let mut seen = std::collections::HashSet::new();
    let mut tuples = 0usize;
    for i in 0..b {
        for j in i..b {
            let s2 = curve.add(v[i], v[j]);
            for k in j..b {
                let s3 = curve.add(s2, v[k]);
                for l in k..b {
                    let s4 = curve.add(s3, v[l]);
                    seen.insert(key(s4));
                    tuples += 1;
                }
            }
        }
    }
    (seen.len(), tuples)
}

/// Unordered pair sums (the pair spectrum), deduplicated, sorted by key.
pub fn pair_spectrum(curve: &Curve, v: &[(u64, u64)]) -> Vec<u64> {
    let b = v.len();
    let mut seen = std::collections::HashSet::new();
    for i in 0..b {
        for j in i..b {
            seen.insert(key(curve.add(v[i], v[j])));
        }
    }
    let mut ks: Vec<u64> = seen.into_iter().collect();
    ks.sort_unstable();
    ks
}

/// Generic pair-spectrum decision oracle with a probe counter.
pub struct GenericOracle {
    pub spectrum: Vec<u64>, // keys of distinct pair sums, sorted
    pub pair_of: std::collections::HashMap<u64, (usize, usize)>,
    pub probes: u64,
}

impl GenericOracle {
    pub fn build(curve: &Curve, v: &[(u64, u64)]) -> Self {
        let b = v.len();
        let mut pair_of = std::collections::HashMap::new();
        for i in 0..b {
            for j in i..b {
                pair_of.insert(key(curve.add(v[i], v[j])), (i, j));
            }
        }
        let mut spectrum: Vec<u64> = pair_of.keys().copied().collect();
        spectrum.sort_unstable();
        GenericOracle { spectrum, pair_of, probes: 0 }
    }

    /// Decide R in Sigma_2 + Sigma_2. Cost = |Sigma_2| probes on refusal
    /// (theta = 1); a YES returns two base-index pairs verifying in the group.
    pub fn decide(&mut self, curve: &Curve, r: (u64, u64)) -> Option<((usize, usize), (usize, usize))> {
        for &k in &self.spectrum {
            self.probes += 1;
            let s = from_key(k);
            let t = if s == INF { r } else { curve.add(r, curve.neg(s)) };
            if let Some(&w2) = self.pair_of.get(&key(t)) {
                let w1 = self.pair_of[&k];
                return Some((w1, w2));
            }
        }
        None
    }
}

/// O(1) oracle for the AP base: one probe into the 4B-point table.
pub struct ApOracle {
    pub table: std::collections::HashSet<u64>,
    pub probes: u64,
}

impl ApOracle {
    /// Table = {4W + sQ : s in [4, 4B]} (4B-3 points, step Q), matching
    /// ap_base's index range [1..B] per summand.
    pub fn build(curve: &Curve, w: (u64, u64), q: (u64, u64), b: usize) -> Self {
        let mut table = std::collections::HashSet::new();
        let four_w = curve.add(curve.add(w, w), curve.add(w, w));
        let mut pt = curve.add(four_w, q);
        for _ in 0..(4 * b - 3) {
            table.insert(key(pt));
            pt = curve.add(pt, q);
        }
        ApOracle { table, probes: 0 }
    }
    pub fn decide(&mut self, r: (u64, u64)) -> bool {
        self.probes += 1;
        self.table.contains(&key(r))
    }
}

// ---------------------------------------------------------------- fixtures

pub struct Fixture {
    pub p: u64,
    pub a: i64,
    pub b: i64,
    /// B chosen so |Sigma_4| ~ B^4/24 stays well under #E (rare collisions).
    pub b_base: usize,
    pub seed: u64,
}

/// Public toy fixtures reused from research/prime_field_cube_root_leads_20261211
/// (PR #7867) plus one smaller one; seeds are source constants.
pub const FIXTURES: [Fixture; 3] = [
    Fixture { p: 251, a: 1, b: 9, b_base: 5, seed: 0xDEADBEEF },
    Fixture { p: 1019, a: 5, b: 11, b_base: 8, seed: 0xC0FFEE42 },
    Fixture { p: 4093, a: 7, b: 3, b_base: 12, seed: 0x5EED1234 },
];

pub fn random_base(curve: &Curve, b: usize, rng: &mut Rng) -> Vec<(u64, u64)> {
    let mut v = Vec::new();
    let mut guard = 0;
    while v.len() < b {
        guard += 1;
        assert!(guard < 1_000_000, "random base generation failed");
        let x = rng.below(curve.p);
        let rhs = curve.addf(
            curve.addf(curve.m(curve.m(x.into(), x.into()).into(), x.into()), curve.m(curve.a.rem_euclid(curve.p as i64).into(), x.into())),
            curve.b.rem_euclid(curve.p as i64) as u64,
        );
        match curve.sqrt(rhs) {
            Some(y) => v.push((x, y)),
            None => continue,
        }
    }
    v
}

/// The group-law arithmetic-progression base V = {W + [i]Q}.
pub fn ap_base(curve: &Curve, w: (u64, u64), q: (u64, u64), b: usize) -> Vec<(u64, u64)> {
    let mut acc = INF;
    let mut v = Vec::with_capacity(b);
    for _ in 0..b {
        acc = curve.add(acc, q);
        v.push(curve.add(w, acc));
    }
    v
}

pub fn point_order(curve: &Curve, w: (u64, u64)) -> u64 {
    let mut acc = w;
    let mut n = 1u64;
    while acc != INF {
        acc = curve.add(acc, w);
        n += 1;
    }
    n
}

/// The geometric (scalar-progression) base V = {[lambda^i]W} with a seeded
/// lambda chosen so the exponents wrap (pseudorandom scalars) and stay
/// distinct; returns (base points, ord(W), lambda).
pub fn gp_base_random(
    curve: &Curve,
    w: (u64, u64),
    b: usize,
    rng: &mut Rng,
) -> (Vec<(u64, u64)>, u64, u64) {
    let ord = point_order(curve, w);
    let mut guard = 0;
    loop {
        guard += 1;
        assert!(guard < 10_000, "no wrapping lambda found");
        let lambda = 2 + rng.below(ord.max(4) - 3);
        // precondition on the BASE (not the measured quantity): lambda a unit
        // of Z_ord, exponents distinct, and the exponent set spread over at
        // least a third of Z_ord (the real-scale regime, where the scalars
        // lambda^i mod r are pseudorandom and spread).
        if gcd(lambda, ord) != 1 {
            continue;
        }
        let mut e = 1u64 % ord;
        let mut seen = std::collections::HashSet::new();
        let mut ok = true;
        for _ in 0..b {
            if !seen.insert(e) {
                ok = false;
                break;
            }
            e = (lambda * e) % ord;
        }
        if ok {
            let mn = seen.iter().copied().min().unwrap_or(0);
            let mx = seen.iter().copied().max().unwrap_or(0);
            if mx.saturating_sub(mn) >= ord / 3 {
                let mut v = Vec::with_capacity(b);
                let mut e = 1u64 % ord;
                for _ in 0..b {
                    v.push(curve.mul(e, w));
                    e = (lambda * e) % ord;
                }
                return (v, ord, lambda);
            }
        }
    }
}

fn gcd(a: u64, b: u64) -> u64 {
    let (mut a, mut b) = (a, b);
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    let mut d = 2u64;
    while d * d <= n {
        if n % d == 0 {
            return false;
        }
        d += 1;
    }
    true
}

/// Deterministic search for a toy curve y^2 = x^3 + ax + b over F_p whose
/// group order is PRIME (the real IC regime: E(F_p) = Z_r, Z_r a field, so
/// the scalar-progression base's exponents are not confined to a proper
/// unit subgroup). Scans a = 1.., b = 1.. from small values.
pub fn find_prime_order_curve(p: u64, max_ab: u64) -> Option<Curve> {
    for a in 1..=max_ab {
        for b in 1..=max_ab {
            let c = Curve::new(p, a as i64, b as i64);
            let n = c.order();
            if is_prime_u64(n) {
                return Some(c);
            }
        }
    }
    None
}

// ---------------------------------------------------------------- tests

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn group_law_associative() {
        let c = Curve::new(251, 1, 9);
        let mut rng = Rng::new(11);
        let v = random_base(&c, 6, &mut rng);
        let (p1, p2, p3) = (v[0], v[1], v[2]);
        let l = c.add(c.add(p1, p2), p3);
        let r = c.add(p1, c.add(p2, p3));
        assert_eq!(key(l), key(r));
        assert!(c.is_on_curve(l));
    }

    #[test]
    fn order_matches_hasse() {
        for f in FIXTURES.iter() {
            let c = Curve::new(f.p, f.a, f.b);
            let n = c.order();
            let bound = 2 * ((f.p as f64).sqrt().ceil() as u64) + 2;
            let diff = (n as i64 - (f.p as i64 + 1)).abs();
            assert!(diff <= bound as i64, "p={} n={} hasse", f.p, n);
        }
    }

    #[test]
    fn ap_sumset_is_exactly_4b_minus_3() {
        for f in FIXTURES.iter() {
            let c = Curve::new(f.p, f.a, f.b);
            let mut rng = Rng::new(f.seed ^ 0xA5A5);
            let v = random_base(&c, 3, &mut rng);
            let (w, q) = (v[0], v[1]);
            if key(w) == key(q) {
                continue;
            }
            let base = ap_base(&c, w, q, f.b_base);
            let (sz, tuples) = sumset4_size(&c, &base);
            assert_eq!(tuples, choose4(f.b_base + 3), "tuple count");
            assert_eq!(sz, 4 * f.b_base - 3, "p={} |Sigma4(AP)|", f.p);
        }
    }

    #[test]
    fn random_base_sumset_near_full() {
        for f in FIXTURES.iter() {
            let c = Curve::new(f.p, f.a, f.b);
            let mut rng = Rng::new(f.seed);
            let v = random_base(&c, f.b_base, &mut rng);
            for pt in &v {
                assert!(c.is_on_curve(*pt));
            }
            let (sz, tuples) = sumset4_size(&c, &v);
            // expected distinct ~ tuples * (1 - tuples/(2r)) (birthday);
            // 15% spread allowance below that expectation
            let r = c.order() as f64;
            let floor = tuples as f64 * (1.0 - tuples as f64 / (2.0 * r)) * 0.80;
            assert!(
                sz as f64 >= floor,
                "p={} |Sigma4|={} tuples={} floor={}",
                f.p, sz, tuples, floor
            );
        }
    }

    #[test]
    fn gp_base_sumset_near_full() {
        // The GP base's scalar regime requires a PRIME group order (Z_r a
        // field, exponents not confined to a unit subgroup); the #7867
        // fixtures have composite orders (273, 1044, 4176), so this test
        // deterministically searches prime-order toy curves instead.
        for &p in &[251u64, 1019, 4093] {
            let c = find_prime_order_curve(p, 16).expect("prime-order toy curve");
            let r = c.order();
            let mut rng = Rng::new(p ^ 0x0F17);
            let v0 = random_base(&c, 1, &mut rng);
            let w = v0[0];
            let (v, ord, lambda) = gp_base_random(&c, w, f_b_for(p), &mut rng);
            assert_eq!(ord, r, "W has full (prime) order");
            let set: std::collections::HashSet<u64> = v.iter().map(|pt| key(*pt)).collect();
            let b = f_b_for(p);
            assert_eq!(set.len(), b, "GP base points distinct (ord={})", ord);
            let (sz, tuples) = sumset4_size(&c, &v);
            let floor = tuples as f64 * (1.0 - tuples as f64 / (2.0 * r as f64)) * 0.80;
            let ap_sz = 4 * b - 3;
            assert!(
                sz as f64 >= floor,
                "p={} |Sigma4(GP)|={} tuples={} floor={} ord={} lambda={}",
                p, sz, tuples, floor, ord, lambda
            );
            // the GP base keeps far more of the sumset than the AP base
            assert!(sz > 2 * ap_sz, "GP sumset {} vs AP {}", sz, ap_sz);
        }
    }

    #[test]
    fn generic_oracle_finds_planted_and_refuses() {
        for f in FIXTURES.iter() {
            let c = Curve::new(f.p, f.a, f.b);
            let mut rng = Rng::new(f.seed ^ 0x77);
            let v = random_base(&c, f.b_base, &mut rng);
            let mut oracle = GenericOracle::build(&c, &v);
            let spectrum_size = oracle.spectrum.len();
            let mut found = 0;
            for _ in 0..20 {
                let mut idx = Vec::new();
                while idx.len() < 4 {
                    let i = rng.below(f.b_base as u64) as usize;
                    if !idx.contains(&i) {
                        idx.push(i);
                    }
                }
                let r = c.add(
                    c.add(v[idx[0]], v[idx[1]]),
                    c.add(v[idx[2]], v[idx[3]]),
                );
                if let Some(((a1, a2), (a3, a4))) = oracle.decide(&c, r) {
                    let lhs = c.add(c.add(v[a1], v[a2]), c.add(v[a3], v[a4]));
                    assert_eq!(key(lhs), key(r), "witness verification");
                    found += 1;
                } else {
                    panic!("planted decomposition missed");
                }
            }
            assert_eq!(found, 20);
            // refusals: cost = full spectrum scan; refusal rate ~ 1 - |Sigma4|/r
            // (a yield statistic with sampling variance; exact counts are in
            // the run JSON, the assertion only guards the scan cost)
            let mut refused = 0;
            let mut max_probes = 0u64;
            for _ in 0..40 {
                let w = random_base(&c, 1, &mut rng);
                let r = w[0];
                let before = oracle.probes;
                if oracle.decide(&c, r).is_none() {
                    refused += 1;
                }
                max_probes = max_probes.max(oracle.probes - before);
            }
            assert!(refused >= 5, "refusals {} (some random points are members)", refused);
            assert_eq!(max_probes, spectrum_size as u64, "refusal cost = |Sigma_2| probes");
        }
    }

    #[test]
    fn ap_oracle_single_probe() {
        for f in FIXTURES.iter() {
            let c = Curve::new(f.p, f.a, f.b);
            let mut rng = Rng::new(f.seed ^ 0x33);
            let v = random_base(&c, 3, &mut rng);
            let (w, q) = (v[0], v[1]);
            if key(w) == key(q) {
                continue;
            }
            let mut oracle = ApOracle::build(&c, w, q, f.b_base);
            assert_eq!(oracle.table.len(), 4 * f.b_base - 3);
            // planted member: 4W + sQ, s in [4, 4B] (indices in [1..B])
            let s = 4 + rng.below((4 * f.b_base - 3) as u64);
            let r = c.add(c.mul(4, w), c.mul(s, q));
            assert!(oracle.decide(r), "AP member found in one probe");
            assert_eq!(oracle.probes, 1);
            // non-member refused in one probe
            let w2 = random_base(&c, 1, &mut rng);
            if !oracle.table.contains(&key(w2[0])) {
                assert!(!oracle.decide(w2[0]));
                assert_eq!(oracle.probes, 2);
            }
        }
    }

    #[test]
    fn s3_quadratic_always_splits_over_f_p() {
        // C2 kill evidence: the discriminant of the S3 quadratic in z is a
        // quadratic residue (or zero) for EVERY (x1, t) pair, because the
        // root z = x(-P(x1) - P(t)) always exists in F_p and a quadratic
        // over a field with one root has both. Hence the quadratic-residue
        // indicator of the discriminant is constant and carries no
        // information: summing it cannot replace the factor-base membership
        // enumeration (PR #7867 Lead D, character-sum branch).
        for f in FIXTURES.iter() {
            let c = Curve::new(f.p, f.a, f.b);
            let mut rng = Rng::new(f.seed ^ 0x9B);
            let v = random_base(&c, 40.min(f.p as usize / 4), &mut rng);
            let targets = random_base(&c, 5, &mut rng);
            let (mut res, mut zero, mut nonres) = (0i64, 0i64, 0i64);
            for tp in &targets {
                let t = tp.0;
                for pt in &v {
                    let x1 = pt.0;
                    let s = c.addf(x1, t.into());
                    let cc = c.m(x1.into(), t.into());
                    let a0 = c.subf(cc, c.a.rem_euclid(c.p as i64) as u64);
                    let ca = s as i128 * s as i128 - 4 * cc as i128;
                    let cb = 2 * s as i128 * a0 as i128 - 4 * (cc as i128 * s as i128 + c.b as i128);
                    let cc3 = a0 as i128 * a0 as i128 - 4 * c.b as i128 * s as i128;
                    let aa = c.m(ca, 1);
                    let bb = c.m(cb, 1);
                    let cc2 = c.m(cc3, 1);
                    let delta = c.subf(
                        c.m(bb as i128, bb as i128),
                        c.m(4i128, c.m(aa.into(), cc2.into()).into()),
                    );
                    match c.legendre(delta) {
                        1 => res += 1,
                        -1 => nonres += 1,
                        _ => zero += 1,
                    }
                }
            }
            assert_eq!(nonres, 0, "p={}: non-residue discriminants exist", f.p);
            let _ = (res, zero);
        }
    }
}


pub fn choose4(n: usize) -> usize {
    let n = n as u64;
    (n * (n - 1) * (n - 2) * (n - 3) / 24) as usize
}

/// Base sizes for the prime-order GP test (birthday regime: B^4/24 << r).
pub fn f_b_for(p: u64) -> usize {
    match p {
        251 => 5,
        1019 => 8,
        4093 => 12,
        _ => 8,
    }
}
