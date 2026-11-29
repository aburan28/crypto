//! Group setup: primitive root, group order, factorization, generator.

use crate::curve::{Curve, Point};
use crate::field::Fp;
use crate::json::{kv, s, u, J};
use crate::rng::Xs64;
use std::collections::{BTreeSet, HashMap};

/// Seed of the stream that draws the random points used for the order computation.
pub const ORDER_SEED: u64 = 2026;
/// Seed of the stream that draws the generator (task card: seed 7).
pub const GEN_SEED: u64 = 7;
/// Certified group order of E_61 (task card / PROTOCOL.md).
pub const N61: u64 = 2_305_843_009_662_956_113;
pub const R61: u64 = 329_406_144_237_565_159;

pub fn mulmod(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % m as u128) as u64
}

pub fn powmod(mut a: u64, mut e: u64, m: u64) -> u64 {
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

/// Deterministic Miller-Rabin for u64 with bases 2..37.
pub fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    const BASES: [u64; 12] = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
    for &b in &BASES {
        if n % b == 0 {
            return n == b;
        }
    }
    let mut d = n - 1;
    let mut s = 0;
    while d % 2 == 0 {
        d /= 2;
        s += 1;
    }
    'outer: for &a in &BASES {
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

pub fn isqrt(n: u128) -> u128 {
    if n < 2 {
        return n;
    }
    let mut x = (n as f64).sqrt() as u128;
    while x * x > n {
        x -= 1;
    }
    while (x + 1) * (x + 1) <= n {
        x += 1;
    }
    x
}

pub fn factor_trial(mut n: u64) -> Vec<(u64, u32)> {
    let mut out = Vec::new();
    let mut d = 2u64;
    while (d as u128) * (d as u128) <= n as u128 {
        if n % d == 0 {
            let mut e = 0;
            while n % d == 0 {
                n /= d;
                e += 1;
            }
            out.push((d, e));
        }
        d += if d == 2 { 1 } else { 2 };
    }
    if n > 1 {
        out.push((n, 1));
    }
    out
}

pub fn factors_json(fs: &[(u64, u32)]) -> J {
    J::A(fs.iter().map(|&(q, e)| J::A(vec![u(q), u(e)])).collect())
}

fn pm1_factors(k: u32) -> Option<Vec<(u64, u32)>> {
    Some(match k {
        17 => vec![(2, 1), (3, 1), (5, 1), (17, 1), (257, 1)],
        19 => vec![(2, 1), (3, 3), (7, 1), (19, 1), (73, 1)],
        31 => vec![(2, 1), (3, 2), (7, 1), (11, 1), (31, 1), (151, 1), (331, 1)],
        61 => vec![
            (2, 1),
            (3, 2),
            (5, 2),
            (7, 1),
            (11, 1),
            (13, 1),
            (31, 1),
            (41, 1),
            (61, 1),
            (151, 1),
            (331, 1),
            (1321, 1),
        ],
        _ => return None,
    })
}

pub fn random_point(c: &Curve, r: &mut Xs64) -> Point {
    loop {
        if let Some(pt) = c.lift_x(r.next() % c.f.p) {
            return pt;
        }
    }
}

/// All m in [lo, hi] with [m]P = O, by baby-step giant-step.
pub fn order_multiples(c: &Curve, p: Point, lo: u64, hi: u64) -> BTreeSet<u64> {
    let w = hi - lo + 1;
    let m = (isqrt(w as u128) as u64 + 1).max(1);
    let mut baby: HashMap<u64, Vec<(u64, u64)>> = HashMap::new();
    let mut cur = Point::Inf;
    for j in 0..=m {
        if let Point::Aff(x, y) = cur {
            baby.entry(x).or_default().push((j, y));
        }
        cur = c.add(cur, p);
    }
    let step = c.mul(p, m);
    let mut g = c.mul(p, lo);
    let mut out = BTreeSet::new();
    let mut i = 0u64;
    loop {
        let base = lo + i * m;
        if base > hi + m {
            break;
        }
        match g {
            Point::Inf => {
                if base <= hi {
                    out.insert(base);
                }
            }
            Point::Aff(x, y) => {
                if let Some(v) = baby.get(&x) {
                    for &(j, yj) in v {
                        // [base]P = [j]P  -> base - j ; [base]P = -[j]P -> base + j
                        if yj == y && base >= j && base - j >= lo && base - j <= hi {
                            out.insert(base - j);
                        }
                        if yj != y && base + j >= lo && base + j <= hi {
                            out.insert(base + j);
                        }
                    }
                }
            }
        }
        g = c.add(g, step);
        i += 1;
    }
    out
}

pub struct Group {
    pub k: u32,
    pub c: Curve,
    pub f: Fp,
    pub g: u64,
    pub pm1: Vec<(u64, u32)>,
    pub n: u64,
    pub n_factors: Vec<(u64, u32)>,
    pub r: u64,
    pub h: u64,
    pub trace: i64,
    pub checks: Vec<(String, J)>,
}

impl Group {
    pub fn new(k: u32) -> Result<Group, String> {
        let pm1 = pm1_factors(k).ok_or("K must be one of 17, 19, 31, 61")?;
        let c = Curve::e40(k);
        let f = c.f;
        let p = f.p;
        let mut checks: Vec<(String, J)> = Vec::new();
        if !is_prime(p) {
            return Err("p not prime".into());
        }
        let prod: u128 = pm1.iter().map(|&(q, e)| (q as u128).pow(e)).product();
        if prod != (p - 1) as u128 || !pm1.iter().all(|&(q, _)| is_prime(q)) {
            return Err("hardcoded factorization of p-1 is wrong".into());
        }
        checks.push(kv("p_minus_1_factorization_verified", J::B(true)));
        // least primitive root
        let mut g = 2u64;
        loop {
            if pm1.iter().all(|&(q, _)| f.pow(g, (p - 1) / q) != 1) {
                break;
            }
            g += 1;
        }
        // discriminant check: 4a^3 + 27 b^2 != 0
        let disc = f.add(f.mul(4, f.mul(c.a, f.sqr(c.a))), f.mul(27, f.sqr(c.b)));
        if disc == 0 {
            return Err("singular curve".into());
        }
        let w = isqrt(4 * p as u128) as u64 + 1; // > 2 sqrt(p)
        let lo = p + 1 - w;
        let hi = p + 1 + w;
        let mut rng = Xs64::new(ORDER_SEED)?;
        let n;
        if k <= 31 {
            let mut cand: Option<BTreeSet<u64>> = None;
            let mut used = 0;
            loop {
                let pt = random_point(&c, &mut rng);
                let m = order_multiples(&c, pt, lo, hi);
                used += 1;
                cand = Some(match cand {
                    None => m,
                    Some(prev) => prev.intersection(&m).copied().collect(),
                });
                let len = cand.as_ref().map(|s| s.len()).unwrap_or(0);
                if len == 0 {
                    return Err("BSGS: empty candidate set".into());
                }
                if used >= 3 && len == 1 {
                    break;
                }
                if used >= 64 {
                    return Err("BSGS: order not unique after 64 points".into());
                }
            }
            n = *cand.unwrap().iter().next().unwrap();
            checks.push(kv("order_method", s("bsgs_hasse_interval")));
            checks.push(kv("bsgs_points_used", u(used as u64)));
            checks.push(kv("hasse_interval", J::A(vec![u(lo), u(hi)])));
            for _ in 0..3 {
                let q = random_point(&c, &mut rng);
                if c.mul(q, n) != Point::Inf {
                    return Err("verification [N]Q = O failed".into());
                }
            }
            checks.push(kv("verified_N_times_Q_is_O_points", u(3u64)));
        } else {
            n = N61;
            if !is_prime(R61) || 7u128 * R61 as u128 != N61 as u128 {
                return Err("certified N61 = 7 * r61 check failed".into());
            }
            let d = N61 as i128 - (p as i128 + 1);
            if (d * d) as u128 > 4 * p as u128 {
                return Err("N61 outside the Hasse interval".into());
            }
            checks.push(kv("order_method", s("certified_constant_verified")));
            checks.push(kv("r_miller_rabin_bases_2_to_37", J::B(true)));
            checks.push(kv("N_in_hasse_interval", J::B(true)));
            let mut some_r_nonzero = false;
            for _ in 0..3 {
                let q = random_point(&c, &mut rng);
                if c.mul(q, n) != Point::Inf {
                    return Err("verification [N]Q = O failed".into());
                }
                if c.mul(q, R61) != Point::Inf {
                    some_r_nonzero = true;
                }
            }
            if !some_r_nonzero {
                return Err("[r]Q = O for all test points".into());
            }
            checks.push(kv("verified_N_times_Q_is_O_points", u(3u64)));
            checks.push(kv("verified_r_times_Q_nonzero", J::B(true)));
        }
        let n_factors = if k == 61 { vec![(7, 1), (R61, 1)] } else { factor_trial(n) };
        let r = n_factors.iter().map(|&(q, _)| q).max().unwrap();
        if !is_prime(r) {
            return Err("largest factor not prime".into());
        }
        let h = n / r;
        let trace = (p as i64 + 1) - n as i64;
        Ok(Group { k, c, f, g, pm1, n, n_factors, r, h, trace, checks })
    }

    pub fn info_json(&self) -> J {
        let mut v = vec![
            kv("k", u(self.k)),
            kv("p", u(self.f.p)),
            kv("curve", s("y^2 = x^3 - 3x + 40")),
            kv("p_minus_1_factorization", factors_json(&self.pm1)),
            kv("primitive_root_g", u(self.g)),
            kv("N", u(self.n)),
            kv("N_factorization", factors_json(&self.n_factors)),
            kv("r", u(self.r)),
            kv("h", u(self.h)),
            kv("trace", J::I(self.trace as i128)),
        ];
        v.extend(self.checks.iter().cloned());
        J::O(v)
    }
}

pub struct Gen {
    /// Working generator (order n_eff).
    pub g: Point,
    /// Unprojected source point: g = [h]src when projected, else g = src.
    pub src: Point,
    pub n_eff: u64,
    pub projected: bool,
    pub tries: u64,
    /// False when no point of exact order N was found (non-cyclic group); the
    /// generator is then the first point of maximal order and N_eff its order.
    pub cyclic_exact_n: bool,
}

/// Order of P given the factorization of the group order N.
pub fn point_order(grp: &Group, pt: Point) -> u64 {
    let c = &grp.c;
    let mut m = grp.n;
    for &(q, _) in &grp.n_factors {
        while m % q == 0 && c.mul(pt, m / q) == Point::Inf {
            m /= q;
        }
    }
    m
}

/// Number of candidate points examined before falling back to the
/// maximal-order point when the group has no point of order N (non-cyclic).
pub const GEN_FALLBACK_TRIES: u64 = 256;

pub fn generator(grp: &Group, project: bool) -> Result<Gen, String> {
    let c = &grp.c;
    let mut rng = Xs64::new(GEN_SEED)?;
    let mut best: Option<(Point, u64, u64)> = None;
    for tries in 1..=10_000u64 {
        let pt = random_point(c, &mut rng);
        if project && grp.h > 1 {
            let g = c.mul(pt, grp.h);
            if g != Point::Inf && c.mul(g, grp.r) == Point::Inf {
                return Ok(Gen { g, src: pt, n_eff: grp.r, projected: true, tries, cyclic_exact_n: true });
            }
        } else {
            if c.mul(pt, grp.n) != Point::Inf {
                return Err("generator candidate fails [N]P = O".into());
            }
            let o = point_order(grp, pt);
            if o == grp.n {
                return Ok(Gen { g: pt, src: pt, n_eff: grp.n, projected: false, tries, cyclic_exact_n: true });
            }
            if best.map(|b| o > b.1).unwrap_or(true) {
                best = Some((pt, o, tries));
            }
            if tries >= GEN_FALLBACK_TRIES {
                let (g, o, t) = best.unwrap();
                return Ok(Gen { g, src: g, n_eff: o, projected: false, tries: t, cyclic_exact_n: false });
            }
        }
    }
    Err("no generator found".into())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn k17_order_is_37_times_3541() {
        let g = Group::new(17).unwrap();
        assert_eq!(g.f.p, 131071);
        assert_eq!(g.n, 131017);
        assert_eq!(g.n_factors, vec![(37, 1), (3541, 1)]);
        assert_eq!(g.r, 3541);
        assert_eq!(g.h, 37);
        let gen = generator(&g, true).unwrap();
        assert_eq!(g.c.mul(gen.g, g.r), Point::Inf);
        let gen = generator(&g, false).unwrap();
        assert_eq!(g.c.mul(gen.g, g.n), Point::Inf);
        assert_ne!(g.c.mul(gen.g, g.r), Point::Inf);
        assert_ne!(g.c.mul(gen.g, 37), Point::Inf);
    }

    #[test]
    fn k61_order_verification() {
        let g = Group::new(61).unwrap();
        assert_eq!(g.n, N61);
        assert_eq!(g.h, 7);
        assert_eq!(g.r, R61);
        assert!(is_prime(R61));
        let gen = generator(&g, true).unwrap();
        assert_eq!(g.c.mul(gen.g, R61), Point::Inf);
        assert_ne!(gen.g, Point::Inf);
    }

    #[test]
    fn small_orders_consistent() {
        for k in [19u32, 31] {
            let g = Group::new(k).unwrap();
            let gen = generator(&g, true).unwrap();
            assert_eq!(g.c.mul(gen.g, gen.n_eff), Point::Inf);
            assert_eq!(g.n, g.h * g.r);
        }
    }
}
