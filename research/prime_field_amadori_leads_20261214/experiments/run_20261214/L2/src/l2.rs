// L2 exact representation-membership arm (enumeration-based, NOT the F4 solver).
//
// For a 4-subset with x-coordinates x1..x4 let P_S(X) = prod (X - x_i) = X^4 + c3 X^3 + c2 X^2 + c1 X + c0.
// A chart f = y - q(x), q = a2 x^2 + s x + t, a2 != 0, has norm
//   N_f(X) = q(X)^2 - (X^3 + a X + b) = a2^2 X^4 + (2 a2 s - 1) X^3 + (s^2 + 2 a2 t) X^2 + (2 s t - a) X + (t^2 - b).
// Membership N_f = lambda * P_S (lambda = a2^2 forced by the X^4 coefficient) is the four equations
//   2 a2 s - 1 = a2^2 c3,  s^2 + 2 a2 t = a2^2 c2,  2 s t - a = a2^2 c1,  t^2 - b = a2^2 c0.
// The first two solve (s,t) from a2 (2 a2 != 0 since p odd); the last two are checked exactly.
// We enumerate every a2 in F_p^*. The alpha = 0 chart is handled structurally (see alpha0_chart).

use crate::arith::*;

#[derive(Clone, Debug)]
pub struct Accepted {
    pub alpha: u64,
    pub s: u64,
    pub t: u64,
    // Sign vector eps with q(x_i) = eps_i * y_i; 0 marks an ambiguous coordinate (y_i = 0).
    pub eps: [i8; 4],
}

pub fn monic_quartic_coeffs(xs: &[u64; 4], p: u64) -> [u64; 4] {
    // returns [c0, c1, c2, c3]
    let e1 = (xs[0] + xs[1] + xs[2] + xs[3]) % p;
    let mut e2 = 0u64;
    let mut e3 = 0u64;
    for i in 0..4 {
        for j in i + 1..4 {
            e2 = (e2 + xs[i] * xs[j]) % p;
            for k in j + 1..4 {
                e3 = (e3 + xs[i] * xs[j] % p * xs[k]) % p;
            }
        }
    }
    let e4 = xs.iter().fold(1u64, |acc, &x| acc * x % p);
    let neg = |v: u64| (p - v % p) % p;
    [e4, neg(e3), e2, neg(e1)]
}

pub struct MemStats {
    pub alpha_candidates: u64,
    pub alpha_accepted: u64,
    pub inconsistent_sign: u64,
}

// Exhaustive alpha enumeration. inv_table[v] = v^{-1} mod p for v in 1..p.
pub fn membership(c: &Curve, pts: &[(u64, u64); 4], inv_table: &[u64]) -> (Vec<Accepted>, MemStats) {
    let p = c.p;
    let xs = [pts[0].0, pts[1].0, pts[2].0, pts[3].0];
    let [c0, c1, c2, c3] = monic_quartic_coeffs(&xs, p);
    let mut out = Vec::new();
    let mut st = MemStats { alpha_candidates: 0, alpha_accepted: 0, inconsistent_sign: 0 };
    for alpha in 1..p {
        st.alpha_candidates += 1;
        let a2 = fmul(alpha, alpha, p);
        let inv2a = inv_table[((2 * alpha) % p) as usize];
        let a2c3 = fmul(a2, c3, p);
        let s = fmul(fadd(1, a2c3, p), inv2a, p);
        let a2c2 = fmul(a2, c2, p);
        let t = fmul(fsub(a2c2, fmul(s, s, p), p), inv2a, p);
        // x^1 equation: 2 s t - a - a2 c1 = 0
        let lhs1 = fsub(fmul(fmul(2, s, p), t, p), c.a, p);
        if lhs1 != fmul(a2, c1, p) {
            continue;
        }
        // x^0 equation: t^2 - b - a2 c0 = 0
        let lhs0 = fsub(fmul(t, t, p), c.b, p);
        if lhs0 != fmul(a2, c0, p) {
            continue;
        }
        let mut eps = [0i8; 4];
        let mut ok = true;
        for i in 0..4 {
            let (x, y) = pts[i];
            let qx = fadd(fadd(fmul(alpha, fmul(x, x, p), p), fmul(s, x, p), p), t, p);
            let neg_y = (p - y) % p;
            if qx == y && qx == neg_y {
                eps[i] = 0;
            } else if qx == y {
                eps[i] = 1;
            } else if qx == neg_y {
                eps[i] = -1;
            } else {
                ok = false;
            }
        }
        if !ok {
            st.inconsistent_sign += 1;
            continue;
        }
        st.alpha_accepted += 1;
        out.push(Accepted { alpha, s, t, eps });
    }
    (out, st)
}

// alpha = 0 (degree-drop) chart, q = s x + t. N_f = (s x + t)^2 - cubic has X^3 coefficient -1
// and X^4 coefficient 0. A monic quartic P_S has X^4 coefficient 1, so N_f = lambda P_S forces
// lambda = 0 and then N_f = 0, contradicting the X^3 coefficient -1. Structurally no alpha=0
// chart is accepted for any subset and any p. The per-(s,t) enumeration below is an explicit
// cross-check, run only where p^2 is small (the driver chooses the cutoff).
pub fn alpha0_structural_accepts() -> u64 {
    0
}

pub fn alpha0_enumerated_accepts(c: &Curve, xs: &[u64; 4]) -> u64 {
    let p = c.p;
    let [c0, c1, c2, c3] = monic_quartic_coeffs(xs, p);
    let pm = [1u64, c3, c2, c1, c0]; // monic P_S coefficients, X^4 first
    let mut hits = 0u64;
    for s in 0..p {
        for t in 0..p {
            // N_f coefficients, X^4 first, alpha = 0
            let nf = [
                0u64,
                p - 1,
                s * s % p,
                (2 * s % p * t % p + p - c.a % p) % p,
                (t * t % p + p - c.b % p) % p,
            ];
            // find lambda from the X^4 coefficient; with alpha=0 lambda must be 0
            let lambda = nf[0] % p;
            let mut all = true;
            for k in 0..5 {
                if nf[k] != lambda * pm[k] % p {
                    all = false;
                    break;
                }
            }
            if all {
                hits += 1;
            }
        }
    }
    hits
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn quartic_coeffs_roots() {
        let p = 101u64;
        let xs = [1u64, 2, 3, 50];
        let [c0, c1, c2, c3] = monic_quartic_coeffs(&xs, p);
        for &x in &xs {
            let mut v = 1u64;
            for coeff in [c3, c2, c1, c0] {
                v = (v * x + coeff) % p;
            }
            assert_eq!(v, 0);
        }
    }

    #[test]
    fn membership_on_planted_zero_sum() {
        // T101: G=(78,4), r=107. Build R1..R4 with R1+R2+R3+R4 = O via R4 = -(R1+R2+R3).
        let c = Curve { p: 101, a: 59, b: 6 };
        let g = Pt::A(78, 4);
        let q = Pt::A(28, 28);
        let r1 = c.mul(3, g);
        let r2 = c.mul(9, c.add(g, q));
        let r3 = c.mul(20, q);
        let s3 = c.add(c.add(r1, r2), r3);
        let r4 = c.neg(s3);
        let pts: Vec<(u64, u64)> = [r1, r2, r3, r4]
            .iter()
            .map(|pt| match pt {
                Pt::A(x, y) => (*x, *y),
                Pt::O => panic!("unexpected O"),
            })
            .collect();
        let mut inv_table = vec![0u64; 101];
        for v in 1..101u64 {
            inv_table[v as usize] = finv(v, 101);
        }
        let arr = [pts[0], pts[1], pts[2], pts[3]];
        let (acc, _) = membership(&c, &arr, &inv_table);
        assert!(!acc.is_empty(), "planted zero-sum must be accepted");
        for a in &acc {
            assert!(a.eps.iter().all(|&e| e != 0));
        }
    }
}
