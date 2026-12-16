//! Lifted short Weierstrass curve E_hat: y^2 = x^3 + A x + B over Z/p^K, its formal group at O,
//! the N-torsion lift, and Ward's elliptic divisibility sequence of a torsion point.

use crate::arith::ModPK;
use std::collections::HashMap;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ProjPt {
    pub x: u128,
    pub y: u128,
    pub z: u128,
}

pub const INF: ProjPt = ProjPt { x: 0, y: 1, z: 0 };

/// Complete addition law (Renes-Costello-Batina 2016, Algorithm 1) on y^2 z = x^3 + a x z^2 + b z^3.
pub fn proj_add(p1: ProjPt, p2: ProjPt, a: u128, b: u128, m: ModPK) -> ProjPt {
    let b3 = m.mul(3, b);
    let t0 = m.mul(p1.x, p2.x);
    let t1 = m.mul(p1.y, p2.y);
    let t2 = m.mul(p1.z, p2.z);
    let t3 = m.add(p1.x, p1.y);
    let t4 = m.add(p2.x, p2.y);
    let t3 = m.mul(t3, t4);
    let t4 = m.add(t0, t1);
    let t3 = m.sub(t3, t4);
    let t4 = m.add(p1.x, p1.z);
    let t5 = m.add(p2.x, p2.z);
    let t4 = m.mul(t4, t5);
    let t5 = m.add(t0, t2);
    let t4 = m.sub(t4, t5);
    let t5 = m.add(p1.y, p1.z);
    let x3 = m.add(p2.y, p2.z);
    let t5 = m.mul(t5, x3);
    let x3 = m.add(t1, t2);
    let t5 = m.sub(t5, x3);
    let z3 = m.mul(a, t4);
    let x3 = m.mul(b3, t2);
    let z3 = m.add(x3, z3);
    let x3 = m.sub(t1, z3);
    let z3 = m.add(t1, z3);
    let y3 = m.mul(x3, z3);
    let t1 = m.add(t0, t0);
    let t1 = m.add(t1, t0);
    let t2 = m.mul(a, t2);
    let t4 = m.mul(b3, t4);
    let t1 = m.add(t1, t2);
    let t2 = m.sub(t0, t2);
    let t2 = m.mul(a, t2);
    let t4 = m.add(t4, t2);
    let t0 = m.mul(t1, t4);
    let y3 = m.add(y3, t0);
    let t0 = m.mul(t5, t4);
    let x3 = m.mul(t3, x3);
    let x3 = m.sub(x3, t0);
    let t0 = m.mul(t3, t1);
    let z3 = m.mul(t5, z3);
    let z3 = m.add(z3, t0);
    ProjPt { x: x3, y: y3, z: z3 }
}

pub fn proj_mul(mut k: u64, mut base: ProjPt, a: u128, b: u128, m: ModPK) -> ProjPt {
    let mut acc = INF;
    while k > 0 {
        if k & 1 == 1 {
            acc = proj_add(acc, base, a, b, m);
        }
        base = proj_add(base, base, a, b, m);
        k >>= 1;
    }
    acc
}

/// True when the point is the identity of E_hat(Z/p^K) exactly: (0 : unit : 0).
pub fn is_identity(pt: ProjPt, m: ModPK) -> bool {
    pt.x == 0 && pt.z == 0 && !pt.y.is_multiple_of(u128::from(m.p))
}

/// Affine (x, y) of a point whose Z is a unit.
pub fn affine(pt: ProjPt, m: ModPK) -> (u128, u128) {
    let iz = m.inv(pt.z).expect("affine point");
    (m.mul(pt.x, iz), m.mul(pt.y, iz))
}

pub fn on_curve(x: u128, y: u128, a: u128, b: u128, m: ModPK) -> bool {
    let rhs = m.add(m.add(m.mul(m.mul(x, x), x), m.mul(a, x)), b);
    m.mul(y, y) == rhs
}

fn log_coeffs(a: u128, b: u128, m: ModPK) -> (u128, u128) {
    // omega/dt = 1 + 2A t^4 + 3B t^6 + O(t^8)  =>  log t = t + (2A/5) t^5 + (3B/7) t^7 + O(t^9).
    (m.mul(m.mul(2, a), m.inv(5).unwrap()), m.mul(m.mul(3, b), m.inv(7).unwrap()))
}

/// Formal logarithm of a point of the formal group (Z divisible by p), t = -X/Y.
/// Exact mod p^7 (t^9 and the p-denominators of later terms vanish for p >= 11).
pub fn formal_log(pt: ProjPt, a: u128, b: u128, m: ModPK) -> u128 {
    assert_eq!(pt.z % u128::from(m.p), 0, "point must reduce to O mod p");
    let t = m.neg(m.mul(pt.x, m.inv(pt.y).expect("Y unit in E_1")));
    assert_eq!(t % u128::from(m.p), 0);
    let t2 = m.mul(t, t);
    let t4 = m.mul(t2, t2);
    let t5 = m.mul(t4, t);
    let t7 = m.mul(t5, t2);
    let (c5, c7) = log_coeffs(a, b, m);
    m.add(t, m.add(m.mul(c5, t5), m.mul(c7, t7)))
}

/// Inverse of `formal_log`: the point of E_1 with logarithm z in pZ.
pub fn formal_exp(z: u128, a: u128, b: u128, m: ModPK) -> ProjPt {
    assert_eq!(z % u128::from(m.p), 0);
    let z2 = m.mul(z, z);
    let z4 = m.mul(z2, z2);
    let z5 = m.mul(z4, z);
    let z7 = m.mul(z5, z2);
    let (c5, c7) = log_coeffs(a, b, m);
    let t = m.sub(z, m.add(m.mul(c5, z5), m.mul(c7, z7)));
    let t3 = m.mul(m.mul(t, t), t);
    let mut w = t3;
    for _ in 0..4 {
        let w2 = m.mul(w, w);
        let w3 = m.mul(w2, w);
        w = m.add(t3, m.add(m.mul(a, m.mul(t, w2)), m.mul(b, w3)));
    }
    // x = t/w, y = -1/w; homogeneous (X:Y:Z) = (-t : 1 : -w).
    ProjPt { x: m.neg(t), y: 1, z: m.neg(w) }
}

/// Naive lift of an F_p point, then delta = (1/N) log_E([N]P) and the exact N-torsion lift.
pub fn delta_and_torsion_lift(x0: u64, y0: u64, n: u64, a: u128, b: u128, m: ModPK) -> (u128, ProjPt) {
    let x = u128::from(x0);
    let rhs = m.add(m.add(m.mul(m.mul(x, x), x), m.mul(a, x)), b);
    let y = m.sqrt_hensel(rhs, y0);
    let naive = ProjPt { x, y, z: 1 };
    let np = proj_mul(n, naive, a, b, m);
    let delta = m.mul(formal_log(np, a, b, m), m.inv(u128::from(n)).expect("gcd(N,p)=1"));
    let tor = proj_add(naive, formal_exp(m.neg(delta), a, b, m), a, b, m);
    (delta, tor)
}

/// Ward EDS evaluator for one point (x, y) of E_hat, with memoised doubling recurrences
/// (O(log n) terms per query instead of a length-n table).
pub struct Eds {
    m: ModPK,
    inv_2y: u128,
    memo: HashMap<u64, u128>,
}

impl Eds {
    pub fn new(x: u128, y: u128, a: u128, b: u128, m: ModPK) -> Self {
        let x2 = m.mul(x, x);
        let x3 = m.mul(x2, x);
        let x4 = m.mul(x2, x2);
        let x6 = m.mul(x4, x2);
        let a2 = m.mul(a, a);
        let a3 = m.mul(a2, a);
        let b2 = m.mul(b, b);
        let ab = m.mul(a, b);
        let mut memo = HashMap::new();
        memo.insert(0, 0);
        memo.insert(1, 1);
        memo.insert(2, m.add(y, y));
        // W_3 = 3x^4 + 6Ax^2 + 12Bx - A^2
        let w3 = m.sub(m.add(m.add(m.mul(3, x4), m.mul(6, m.mul(a, x2))), m.mul(12, m.mul(b, x))), a2);
        memo.insert(3, w3);
        // W_4 = 4y (x^6 + 5Ax^4 + 20Bx^3 - 5A^2x^2 - 4ABx - 8B^2 - A^3)
        let mut inner = m.add(m.add(x6, m.mul(5, m.mul(a, x4))), m.mul(20, m.mul(b, x3)));
        inner = m.sub(inner, m.mul(5, m.mul(a2, x2)));
        inner = m.sub(inner, m.mul(4, m.mul(ab, x)));
        inner = m.sub(inner, m.mul(8, b2));
        inner = m.sub(inner, a3);
        memo.insert(4, m.mul(m.mul(4, y), inner));
        Eds { m, inv_2y: m.inv(m.add(y, y)).expect("2y unit"), memo }
    }

    pub fn w(&mut self, n: u64) -> u128 {
        if let Some(&v) = self.memo.get(&n) {
            return v;
        }
        let m = self.m;
        let h = n / 2;
        let v = if n % 2 == 1 {
            // W_{2h+1} = W_{h+2} W_h^3 - W_{h-1} W_{h+1}^3
            let (wh, wh1, wh2, whm) = (self.w(h), self.w(h + 1), self.w(h + 2), self.w(h - 1));
            let c0 = m.mul(m.mul(wh, wh), wh);
            let c1 = m.mul(m.mul(wh1, wh1), wh1);
            m.sub(m.mul(wh2, c0), m.mul(whm, c1))
        } else {
            // W_{2h} = (W_h / 2y)(W_{h+2} W_{h-1}^2 - W_{h-2} W_{h+1}^2)
            let (wh, wh1, wh2, whm, whm2) = (self.w(h), self.w(h + 1), self.w(h + 2), self.w(h - 1), self.w(h - 2));
            let t1 = m.mul(wh2, m.mul(whm, whm));
            let t2 = m.mul(whm2, m.mul(wh1, wh1));
            m.mul(m.mul(wh, self.inv_2y), m.sub(t1, t2))
        };
        self.memo.insert(n, v);
        v
    }
}

#[derive(Clone, Debug)]
pub struct EdsInfo {
    pub w_n_zero: bool,
    pub period_ok: bool,
    pub b_const: u128,
    pub lambda: u128,
    /// W_1..W_10 at index 1..=10 (index 0 unused = 0).
    pub w: [u128; 11],
}

/// Periodicity constants and the height Lambda = -log_p(b^2)/(4N) of the N-torsion point (x, y).
pub fn eds_info(x: u128, y: u128, n: u64, a: u128, b: u128, m: ModPK) -> EdsInfo {
    let mut e = Eds::new(x, y, a, b, m);
    let w_n_zero = e.w(n) == 0;
    let (w1n, w2n) = (e.w(n + 1), e.w(n + 2));
    let inv_2y = e.inv_2y;
    let b_const = m.mul(m.mul(w2n, inv_2y), m.inv(w1n).expect("W_{N+1} unit"));
    let a_const = m.mul(w1n, m.inv(b_const).expect("b unit"));
    let mut period_ok = true;
    let mut bp = b_const;
    for j in 1..=5u64 {
        if m.mul(m.mul(a_const, bp), e.w(j)) != e.w(n + j) {
            period_ok = false;
        }
        bp = m.mul(bp, b_const);
    }
    let log_b2 = m.padic_log(m.mul(b_const, b_const));
    let lambda = m.neg(m.mul(log_b2, m.inv(4 * u128::from(n)).expect("4N unit")));
    let mut w = [0u128; 11];
    for (j, slot) in w.iter_mut().enumerate().skip(1) {
        *slot = e.w(j as u64);
    }
    EdsInfo { w_n_zero, period_ok, b_const, lambda, w }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn formal_log_exp_additive_mod_101_pow_7() {
        let m = ModPK::new(101, 7);
        let (a, b) = (3u128, 7u128);
        let (z1, z2) = (101 * 17u128, 101 * 43u128);
        let (p1, p2) = (formal_exp(z1, a, b, m), formal_exp(z2, a, b, m));
        let p12 = proj_add(p1, p2, a, b, m);
        assert_eq!(formal_log(p1, a, b, m), z1);
        assert_eq!(formal_log(p2, a, b, m), z2);
        assert_eq!(formal_log(p12, a, b, m), m.add(z1, z2));
        assert_eq!(formal_exp(formal_log(p12, a, b, m), a, b, m), affine_norm(p12, m));
    }

    fn affine_norm(pt: ProjPt, m: ModPK) -> ProjPt {
        // Compare in the (-t : 1 : -w) normal form: scale so Y = 1.
        let iy = m.inv(pt.y).unwrap();
        ProjPt { x: m.mul(pt.x, iy), y: 1, z: m.mul(pt.z, iy) }
    }

    /// Smallest-b prime-order curve over F_101 with a = 3, and its first point.
    fn p101() -> (u64, u64, u64, u64, u64, u64) {
        let p = 101u64;
        for b in 1..50u64 {
            let mut cnt = 1u64;
            for x in 0..p {
                let rhs = (x * x % p * x + 3 * x + b) % p;
                if rhs == 0 {
                    cnt += 1;
                } else if crate::fp::modpow(rhs, (p - 1) / 2, p) == 1 {
                    cnt += 2;
                }
            }
            if cnt != p && crate::fp::is_prime(cnt) {
                for x in 1..p {
                    let rhs = (x * x % p * x + 3 * x + b) % p;
                    if let Some(y) = crate::fp::sqrt_mod(rhs, p) {
                        if y != 0 {
                            return (p, 3, b, cnt, x, y);
                        }
                    }
                }
            }
        }
        panic!("no curve");
    }

    #[test]
    fn torsion_lift_periodicity_and_laws_on_p101() {
        let (p, a, b, n, x0, y0) = p101();
        let m = ModPK::new(p, 7);
        let (ah, bh) = (u128::from(a), u128::from(b));
        let (delta, tor) = delta_and_torsion_lift(x0, y0, n, ah, bh, m);
        assert_eq!(delta % u128::from(p), 0);
        assert!(is_identity(proj_mul(n, tor, ah, bh, m), m), "[N] P_tor = O mod p^7");
        let (x, y) = affine(tor, m);
        assert!(on_curve(x, y, ah, bh, m));
        let info = eds_info(x, y, n, ah, bh, m);
        assert!(info.w_n_zero, "W_N = 0 mod p^7");
        assert!(info.period_ok, "W_{{N+j}} = a b^j W_j");
        // P2': Lambda([k]G) = k^2 Lambda(G) + log_p(W_k) for k = 2..10.
        for k in 2..=10u64 {
            let kt = proj_mul(k, tor, ah, bh, m);
            let (xk, yk) = affine(kt, m);
            let ik = eds_info(xk, yk, n, ah, bh, m);
            let want = m.add(m.mul(u128::from(k * k), info.lambda), m.padic_log(info.w[k as usize]));
            assert_eq!(ik.lambda, want, "P2' at k={k}");
            assert_ne!(ik.lambda, m.mul(u128::from(k * k), info.lambda), "naive P2 must fail at k={k}");
        }
        // P1' on (P, Q) = (3G, 2G): x(P_tor) - x(Q_tor).
        let lam = |s: u64| {
            let t = proj_mul(s, tor, ah, bh, m);
            let (xs, ys) = affine(t, m);
            (eds_info(xs, ys, n, ah, bh, m).lambda, xs)
        };
        let (l5, _) = lam(5);
        let (l1, _) = lam(1);
        let (l3, x3) = lam(3);
        let (l2, x2) = lam(2);
        let lhs = m.sub(m.add(l5, l1), m.add(m.mul(2, l3), m.mul(2, l2)));
        assert_eq!(lhs, m.padic_log(m.sub(x3, x2)), "P1' parallelogram law");
    }

    #[test]
    fn memoised_eds_matches_linear_table() {
        let (p, a, b, n, x0, y0) = p101();
        let m = ModPK::new(p, 7);
        let (ah, bh) = (u128::from(a), u128::from(b));
        let (_, tor) = delta_and_torsion_lift(x0, y0, n, ah, bh, m);
        let (x, y) = affine(tor, m);
        let mut e = Eds::new(x, y, ah, bh, m);
        let inv_2y = m.inv(m.add(y, y)).unwrap();
        let mut w = vec![0u128; 150];
        w[1] = 1;
        w[2] = e.w(2);
        w[3] = e.w(3);
        w[4] = e.w(4);
        for k in 5..150usize {
            let h = k / 2;
            w[k] = if k % 2 == 1 {
                let c0 = m.mul(m.mul(w[h], w[h]), w[h]);
                let c1 = m.mul(m.mul(w[h + 1], w[h + 1]), w[h + 1]);
                m.sub(m.mul(w[h + 2], c0), m.mul(w[h - 1], c1))
            } else {
                let t1 = m.mul(w[h + 2], m.mul(w[h - 1], w[h - 1]));
                let t2 = m.mul(w[h - 2], m.mul(w[h + 1], w[h + 1]));
                m.mul(m.mul(w[h], inv_2y), m.sub(t1, t2))
            };
        }
        let mut fresh = Eds::new(x, y, ah, bh, m);
        for k in 1..150u64 {
            assert_eq!(fresh.w(k), w[k as usize]);
        }
    }
}
