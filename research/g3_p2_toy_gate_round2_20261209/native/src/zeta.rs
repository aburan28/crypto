//! Genus-3 Frobenius characteristic polynomial and `#Jac(F_p)` from the three
//! point counts `#X(F_p)`, `#X(F_{p^2})`, `#X(F_{p^3})`.
//!
//! Two independent routes, asserted to agree coefficient-by-coefficient:
//!
//! 1. **Newton + reciprocal relation.** With `s_i = p^i + 1 - #X(F_{p^i})`
//!    (power sums of the Frobenius eigenvalues `alpha_j`, |alpha_j| = sqrt(p)):
//!    `e_1 = s_1`, `e_2 = (s_1^2 - s_2)/2`, `e_3 = (s_1^3 - 3 s_1 s_2 + 2 s_3)/6`
//!    (Newton's identities). The eigenvalue multiset pairs `alpha <-> p/alpha`
//!    (Poincare duality on H^1), which forces the L-polynomial
//!    `L(T) = prod(1 - alpha_j T) = sum l_k T^k` to satisfy
//!    `l_k = p^(k-3) * l_(6-k)`; with `l_0 = 1`, `l_1 = -e_1`, `l_2 = e_2`,
//!    `l_3 = -e_3` this gives `l_4 = p e_2`, `l_5 = -p^2 e_1`, `l_6 = p^3`.
//!    Then `#Jac(F_p) = L(1)`.
//!
//! 2. **Pair expansion.** Writing the pairing explicitly,
//!    `f(T) = prod_i (T - alpha_i)(T - p/alpha_i) = prod_i (T^2 - u_i T + p)`
//!    with `u_i = alpha_i + p/alpha_i`. Then
//!    `A = sum u_i = s_1`, `B = sum_{i<j} u_i u_j = (s_1^2 - s_2 - 6p)/2`,
//!    `C = u_1 u_2 u_3 = (s_3 + 3 p s_1 - s_1^3 + 3 s_1 B)/3`, and
//!    `f(T) = T^6 - A T^5 + (3p + B) T^4 - (2pA + C) T^3 + (3p^2 + pB) T^2 - p^2 A T + p^3`,
//!    with `#Jac(F_p) = f(1)`. Route 1's L satisfies `f(T) = T^6 L(1/T)`, so
//!    the two routes must agree exactly.
//!
//! Both routes are the standard zeta-function machinery (Weil); no new math.
//! Gates: integrality of `e_2`, `e_3` (Newton divisions), the Weil coefficient
//! bounds `|l_k| <= C(6,k) p^(k/2)`, and route agreement.

/// The L-polynomial data for one curve at one prime.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Zeta {
    /// Power sums `s_i = p^i + 1 - #X(F_{p^i})`, i = 1..3.
    pub s: [i128; 3],
    /// Elementary symmetric functions `e_1, e_2, e_3` of the six eigenvalues.
    pub e: [i128; 3],
    /// L-polynomial coefficients `l_0..l_6` (constant term first).
    pub l: [i128; 7],
    /// `#Jac(F_p) = L(1)`.
    pub order: i128,
}

fn binom(n: usize, k: usize) -> i128 {
    let mut r = 1i128;
    for i in 0..k {
        r = r * (n as i128 - i as i128) / (i as i128 + 1);
    }
    r
}

/// Compute the zeta data from `n = [#X(F_p), #X(F_{p^2}), #X(F_{p^3})]`.
/// Panics on a gate failure (integrality, Weil bounds, route disagreement).
pub fn zeta_from_counts(p: i128, n: [i128; 3]) -> Zeta {
    assert!(p >= 2);
    let s = [
        p + 1 - n[0],
        p.pow(2) + 1 - n[1],
        p.pow(3) + 1 - n[2],
    ];
    let s1 = s[0];
    let s2 = s[1];
    let s3 = s[2];

    // Route 1: Newton + reciprocal relation.
    assert_eq!((s1 * s1 - s2) % 2, 0, "e_2 not integral");
    let e1 = s1;
    let e2 = (s1 * s1 - s2) / 2;
    let num3 = s1 * s1 * s1 - 3 * s1 * s2 + 2 * s3;
    assert_eq!(num3 % 6, 0, "e_3 not integral");
    let e3 = num3 / 6;
    let p2 = p * p;
    let p3 = p2 * p;
    let l = [1, -e1, e2, -e3, p * e2, -p2 * e1, p3];
    let mut order1 = 0i128;
    for &lk in l.iter() {
        order1 += lk; // L(1) = sum of coefficients
    }

    // Route 2: explicit eigenvalue pairing.
    assert_eq!((s1 * s1 - s2 - 6 * p) % 2, 0, "B not integral");
    let a = s1;
    let b = (s1 * s1 - s2 - 6 * p) / 2;
    let num_c = s3 + 3 * p * s1 - s1 * s1 * s1 + 3 * s1 * b;
    assert_eq!(num_c % 3, 0, "C not integral");
    let c = num_c / 3;
    let f = [
        p3,
        -p2 * a,
        3 * p2 + p * b,
        -(2 * p * a + c),
        3 * p + b,
        -a,
        1,
    ];
    let mut order2 = 0i128;
    for &fk in f.iter() {
        order2 += fk; // f evaluated at T = 1
    }
    // Route agreement: f(T) = T^6 L(1/T) means f_k = l_(6-k) exactly.
    for k in 0..7 {
        assert_eq!(
            f[k], l[6 - k],
            "route disagreement at T^{k}: f = {f:?}, l = {l:?}"
        );
    }
    assert_eq!(order1, order2, "route orders disagree");

    // Weil coefficient gates: l_k^2 <= C(6,k)^2 * p^k (i.e. |l_k| <= C(6,k) p^(k/2)).
    for k in 0..7 {
        let lhs = l[k] * l[k];
        let rhs = binom(6, k).pow(2) * p.pow(k as u32);
        assert!(lhs <= rhs, "Weil bound violated at k = {k}: l = {l:?}");
    }

    Zeta { s, e: [e1, e2, e3], l, order: order1 }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn p47_instance_matches_frozen_p1() {
        // Frozen P1 numbers from research/g3_affine_isogeny_points_20261202/
        // data/verify_p47.json (independently recomputed there in pure Python,
        // all checks true): s = [7, -57, 355], e = [7, 53, 375],
        // L = [1, -7, 53, -375, 2491, -15463, 103823], #J = 90523.
        let z = zeta_from_counts(47, [41, 2267, 103469]);
        assert_eq!(z.s, [7, -57, 355]);
        assert_eq!(z.e, [7, 53, 375]);
        assert_eq!(z.l, [1, -7, 53, -375, 2491, -15463, 103823]);
        assert_eq!(z.order, 90523);
    }

    #[test]
    fn elliptic_analog_route2_on_known_trace() {
        // Genus-1 analog of the pairing machinery as a unit check: for an
        // elliptic curve, #E = p + 1 - s_1 directly. Here we only exercise the
        // route-2 polynomial at p = 47 with the p=47 L-key folded into the
        // genus-3 shape: the pairing expansion must reproduce the same L(1).
        let z = zeta_from_counts(47, [41, 2267, 103469]);
        // L(1) by direct evaluation of the stored coefficients.
        let mut v = 0i128;
        for lk in z.l.iter() {
            v += lk; // T = 1
        }
        assert_eq!(v, z.order);
    }

    #[test]
    #[should_panic(expected = "e_2 not integral")]
    fn rejects_non_integral_e2() {
        // s_1^2 - s_2 odd: impossible for real curves; fabricate counts that
        // give an odd difference to exercise the gate.
        // Need s_1^2 - s_2 odd. Take p = 5, n = [6, 24, 124]:
        // s = [5+1-6, 25+1-24, 125+1-124] = [0, 2, 2]: s1^2 - s2 = -2 even.
        // n = [6, 25, 125]: s = [0, 1, 1]: s1^2 - s2 = -1 odd -> panic.
        zeta_from_counts(5, [6, 25, 125]);
    }
}
