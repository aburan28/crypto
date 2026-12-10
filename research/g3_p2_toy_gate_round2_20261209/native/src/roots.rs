//! Increment 4a — root-finding for the irreducible septic `f` of the frozen
//! instance over the tower.
//!
//! `f` (instance.rs, F_47) is an irreducible septic, so its 7 roots form one
//! Frobenius orbit and all lie in `F_{p^7} ⊂ F_{p^28}`. They are found by
//! Cantor-Zassenhaus splitting in `F_{p^28}[x]`:
//!
//! - elements of the subfield `F_{p^7}` are produced deterministically by
//!   trace projection: `Tr(z) = z + z^{p^7} + z^{p^14} + z^{p^21}` (fixed by
//!   `y^{p^7} = y` because `z^{p^28} = z`);
//! - a split step computes `R = (x + y)^E mod f` with `E = (p^7 - 1)/2`
//!   (fits u64: 47^7 = 506,623,120,463) and `h = gcd(f, R - 1)`: for a root
//!   `r`, `(r + y)^E = +-1` in `F_{p^7}` (quadratic character of `r + y`),
//!   so `h` collects the roots with character +1 and `f/h` the rest; a
//!   random `y` splits roughly evenly, and the recursion bottoms out at
//!   linear factors.
//!
//! Polynomial arithmetic is in `F_{p^28}[x]` reduced mod `f` (degree < 7);
//! `f` is monic, so `x^7 = -(f_0 + f_1 x + ... + f_6 x^6)` drives the
//! reduction.

use crate::ff::Field;
use crate::instance::C_F;
use crate::tower::{El, Tower};

/// Polynomial arithmetic modulo the monic septic `f` (little-endian
/// coefficients, length 7 after reduction).
mod polyf {
    use super::*;

    pub fn mul_mod(t: &Tower, a: &[El], b: &[El]) -> Vec<El> {
        let f = C_F;
        let mut c = vec![t.zero(); a.len() + b.len() - 1];
        for (i, ai) in a.iter().enumerate() {
            if t.is_zero(ai) {
                continue;
            }
            for (j, bj) in b.iter().enumerate() {
                if t.is_zero(bj) {
                    continue;
                }
                c[i + j] = t.add(&c[i + j], &t.mul(ai, bj));
            }
        }
        // Reduce mod f: x^d = x^{d-7} * x^7 = -x^{d-7} * (f_0 + ... + f_6 x^6).
        for d in (7..c.len()).rev() {
            let cd = c[d].clone();
            if t.is_zero(&cd) {
                continue;
            }
            c[d] = t.zero();
            let off = d - 7;
            for i in 0..7 {
                let fi = t.from_u64(f[i]);
                c[i + off] = t.sub(&c[i + off], &t.mul(&cd, &fi));
            }
        }
        c.truncate(7);
        trim(t, &mut c);
        c
    }

    pub fn powmod(t: &Tower, a: &[El], e: u64) -> Vec<El> {
        let mut r = vec![t.one()];
        let mut b = a.to_vec();
        let mut e = e;
        while e > 0 {
            if e & 1 == 1 {
                r = mul_mod(t, &r, &b);
            }
            b = mul_mod(t, &b, &b);
            e >>= 1;
        }
        r
    }

    /// GCD of two polynomials over F_{p^28} (Euclidean, monic-normalised).
    pub fn gcd(t: &Tower, a: &[El], b: &[El]) -> Vec<El> {
        let mut a = a.to_vec();
        let mut b = b.to_vec();
        trim(t, &mut a);
        trim(t, &mut b);
        while !(b.len() == 1 && t.is_zero(&b[0])) {
            let r = poly_mod(t, &a, &b);
            a = b;
            b = r;
        }
        // Monic normalise.
        let inv = t.inv(a.last().unwrap());
        a.iter().map(|c| t.mul(c, &inv)).collect()
    }

    /// Remainder of a by m (m monic).
    pub fn poly_mod(t: &Tower, a: &[El], m: &[El]) -> Vec<El> {
        let mut a = a.to_vec();
        trim(t, &mut a);
        let dm = m.len() - 1;
        let inv = t.inv(m.last().unwrap());
        while a.len() > dm && !(a.len() == 1 && t.is_zero(&a[0])) {
            let c = t.mul(a.last().unwrap(), &inv);
            let shift = a.len() - 1 - dm;
            for i in 0..=dm {
                a[shift + i] = t.sub(&a[shift + i], &t.mul(&c, &m[i]));
            }
            trim(t, &mut a);
        }
        trim(t, &mut a);
        a
    }

    /// Exact division a / b (b monic, b | a assumed).
    pub fn div_exact(t: &Tower, a: &[El], b: &[El]) -> Vec<El> {
        let mut a = a.to_vec();
        trim(t, &mut a);
        let dm = b.len() - 1;
        let mut q = vec![t.zero(); a.len().saturating_sub(dm) + 1];
        while a.len() > dm && !(a.len() == 1 && t.is_zero(&a[0])) {
            let c = a[a.len() - 1].clone(); // b monic: leading coeff 1
            let shift = a.len() - 1 - dm;
            q[shift] = c.clone();
            for i in 0..=dm {
                a[shift + i] = t.sub(&a[shift + i], &t.mul(&c, &b[i]));
            }
            trim(t, &mut a);
        }
        trim(t, &mut q);
        q
    }

    fn trim(t: &Tower, a: &mut Vec<El>) {
        while a.len() > 1 && t.is_zero(a.last().unwrap()) {
            a.pop();
        }
    }
}

/// `z^{p^7}` by nested exponent-47 powmods (7 Frobenius steps).
fn frob7(t: &Tower, z: &El) -> El {
    let mut y = z.clone();
    for _ in 0..7 {
        y = t.pow(&y, 47);
    }
    y
}

/// Trace projection `Tr(z) = z + z^{p^7} + z^{p^14} + z^{p^21} ∈ F_{p^7}`.
fn trace_to_p7(t: &Tower, z: &El) -> El {
    let z7 = frob7(t, z);
    let z14 = frob7(t, &z7);
    let z21 = frob7(t, &z14);
    let acc = t.add(&t.add(z, &z7), &t.add(&z14, &z21));
    acc
}

/// Deterministic cascade of F_{p^7} elements: y_j = Tr(j*var + (j+1)*var^2
/// ...) — here simply Tr(from_u64(j+1) * var + from_u64(j+2)) for j = 0, 1, ...
fn y_candidates(t: &Tower) -> impl Iterator<Item = El> + '_ {
    let var: El = {
        let mut v = vec![0u64; 28];
        v[1] = 1;
        v
    };
    let mut j = 0u64;
    std::iter::from_fn(move || {
        let a = t.from_u64(j + 1);
        let b = t.from_u64(j + 2);
        let z = t.add(&t.mul(&a, &var), &b);
        j += 1;
        Some(trace_to_p7(t, &z))
    })
}

/// Split `f` completely and return its 7 roots (as tower elements), in the
/// order found. Panics if `f` does not split (it must, over F_{p^7}).
pub fn septic_roots(t: &Tower) -> Vec<El> {
    let f: Vec<El> = C_F.iter().map(|&c| t.from_u64(c)).collect();
    // E = (p^7 - 1)/2.
    let e = (47u64.pow(7) - 1) / 2;
    let mut out: Vec<El> = Vec::new();
    let mut stack: Vec<Vec<El>> = vec![f.clone()];
    let mut ys = y_candidates(t);
    while let Some(poly) = stack.pop() {
        if poly.len() == 1 && t.is_zero(&poly[0]) {
            continue;
        }
        if poly.len() <= 2 {
            // Linear factor c1*x + c0: root = -c0/c1.
            if poly.len() == 2 {
                let root = t.neg(&t.div_like(&poly[0], &poly[1]));
                out.push(root);
            }
            continue;
        }
        // Split attempt with the next candidate y.
        let Some(y) = ys.next() else {
            panic!("ran out of split candidates");
        };
        let xy = vec![y, t.one()]; // y + x
        let r = polyf::powmod(t, &xy, e);
        // R - 1.
        let mut rm1 = r.clone();
        while rm1.len() < 2 {
            rm1.push(t.zero());
        }
        rm1[0] = t.sub(&rm1[0], &t.one());
        let h = polyf::gcd(t, &poly, &rm1);
        if h.len() == 1 || h.len() == poly.len() {
            // No split (h = 1, or h = poly since both are monic): next y.
            stack.push(poly);
            continue;
        }
        let q = polyf::div_exact(t, &poly, &h);
        stack.push(h);
        stack.push(q);
    }
    out
}

impl Tower {
    /// a / b in the field (b nonzero).
    fn div_like(&self, a: &El, b: &El) -> El {
        self.mul(a, &self.inv(b))
    }
}

/// Evaluate a polynomial (coefficients little-endian) at `x`.
fn poly_eval(t: &Tower, a: &[El], x: &El) -> El {
    let mut acc = t.zero();
    for c in a.iter().rev() {
        acc = t.add(&t.mul(&acc, x), c);
    }
    acc
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::OnceLock;

    fn tower() -> &'static Tower {
        static T: OnceLock<Tower> = OnceLock::new();
        T.get_or_init(Tower::new)
    }

    #[test]
    fn septic_splits_into_seven_roots() {
        let t = tower();
        let roots = septic_roots(t);
        assert_eq!(roots.len(), 7, "expected 7 roots, got {}", roots.len());
        // Each root satisfies f(r) = 0.
        let f: Vec<El> = C_F.iter().map(|&c| t.from_u64(c)).collect();
        for r in &roots {
            assert!(t.is_zero(&poly_eval(t, &f, r)), "f(r) != 0");
        }
        // Distinct.
        let mut sorted = roots.clone();
        sorted.sort();
        let n_uniq: Vec<&El> = sorted.iter().collect();
        assert_eq!(n_uniq.windows(2).filter(|w| w[0] != w[1]).count(), 6, "roots not distinct");
    }

    #[test]
    fn roots_form_one_frobenius_orbit() {
        let t = tower();
        let roots = septic_roots(t);
        // Frobenius r -> r^47 permutes the roots in a single 7-cycle
        // (f irreducible): starting from one root, the orbit covers all 7.
        let r0 = &roots[0];
        let mut orb = vec![r0.clone()];
        let mut cur = r0.clone();
        for _ in 0..6 {
            cur = t.pow(&cur, 47);
            orb.push(cur.clone());
        }
        for o in &orb {
            assert!(roots.iter().any(|r| r == o), "orbit element not a root");
        }
        // The 7th Frobenius step returns to the start.
        let back = t.pow(&orb[6], 47);
        assert_eq!(back, *r0, "Frobenius^7 != identity on the root");
    }
}


/// The 7 roots in Frobenius orbit order: r_0, r_0^p, r_0^{p^2}, ...,
/// r_0^{p^6} (f irreducible: one orbit). Matches the study's `orbit`
/// (build.py: orbit = [z]; orbit.append(orbit[-1]^p) x6).
pub fn orbit_roots(t: &Tower) -> Vec<El> {
    let roots = septic_roots(t);
    let r0 = &roots[0];
    let mut orb = vec![r0.clone()];
    let mut cur = r0.clone();
    for _ in 0..6 {
        let next = t.pow(&cur, 47);
        cur = next;
        orb.push(cur.clone());
    }
    // Sanity: the orbit is exactly the root set.
    for o in &orb {
        assert!(roots.iter().any(|r| r == o), "orbit element not a root");
    }
    orb
}

/// The `es` values of the theta chain (build.py / census): the 8 Weierstrass
/// values u_i = 1/(r_i - t) for the orbit-ordered roots (u_7 = 0 for the
/// point at infinity), rearranged by the kernel relabelling sigma_l0:
/// es[i] = us[sigma(i)].
///
/// For the frozen instance t = 4 (the census row's `t`) and
/// sigma_l0 = [0,1,2,3,6,7,5,4] (kernel.rs, recomputed from the frozen frame).
pub fn es_values(t: &Tower, t_param: u64) -> Vec<El> {
    let orb = orbit_roots(t);
    let tp = t.from_u64(t_param);
    let mut us: Vec<El> = Vec::with_capacity(8);
    for r in &orb {
        let d = t.sub(r, &tp);
        us.push(t.inv(&d));
    }
    us.push(t.zero()); // infinity
    let sigma = crate::kernel::compute_sigma_l0();
    sigma.iter().map(|&i| us[i].clone()).collect()
}

#[cfg(test)]
mod es_tests {
    use super::*;
    use crate::instance::C_F;
    use std::sync::OnceLock;

    fn tower() -> &'static Tower {
        static T: OnceLock<Tower> = OnceLock::new();
        T.get_or_init(Tower::new)
    }

    #[test]
    fn es_values_match_the_construction() {
        let t = tower();
        let es = es_values(t, 4);
        assert_eq!(es.len(), 8);
        // sigma_l0 = [0,1,2,3,6,7,5,4]: sigma(5) = 7, so es[5] = us[7] = 0
        // (the point at infinity).
        assert!(t.is_zero(&es[5]), "es[5] should be 0 (infinity)");
        // Every other es[i] is nonzero and inv(es[i]) + 4 is a root of f.
        let f: Vec<El> = C_F.iter().map(|&c| t.from_u64(c)).collect();
        let roots = septic_roots(t);
        for (i, e) in es.iter().enumerate() {
            if i == 5 {
                continue;
            }
            assert!(!t.is_zero(e), "es[{i}] zero");
            let inv_e = t.inv(e);
            let x = t.add(&inv_e, &t.from_u64(4)); // inv(es) + t
            assert!(
                roots.iter().any(|r| r == &x),
                "es[{i}]: inv(es) + 4 is not a root of f"
            );
            // And it really is a root: f(x) = 0.
            let mut acc = t.zero();
            for c in f.iter().rev() {
                acc = t.add(&t.mul(&acc, &x), c);
            }
            assert!(t.is_zero(&acc), "es[{i}]: f(x) != 0");
        }
        // The 7 nonzero es values are distinct.
        let mut nz: Vec<El> = es.iter().enumerate().filter(|(i, _)| *i != 5).map(|(_, e)| e.clone()).collect();
        nz.sort();
        let uniq = nz.windows(2).filter(|w| w[0] != w[1]).count();
        assert_eq!(uniq, 6, "nonzero es values not distinct");
    }

    #[test]
    fn orbit_roots_are_a_frobenius_cycle() {
        let t = tower();
        let orb = orbit_roots(t);
        assert_eq!(orb.len(), 7);
        // Each successive element is the previous one's Frobenius image.
        for i in 0..6 {
            assert_eq!(t.pow(&orb[i], 47), orb[i + 1], "orbit step {i}");
        }
        // Frobenius^7 returns to the start.
        assert_eq!(t.pow(&orb[6], 47), orb[0]);
    }
}

/// The 8 raw Weierstrass values u_i = 1/(r_i - t) in Frobenius-orbit order,
/// plus u_7 = 0 for the point at infinity — J(C)'s own branch data in the
/// even model (NOT the kernel-rearranged `es` of `es_values`).
pub fn raw_u_values(t: &Tower, t_param: u64) -> Vec<El> {
    let orb = orbit_roots(t);
    let tp = t.from_u64(t_param);
    let mut us: Vec<El> = Vec::with_capacity(8);
    for r in &orb {
        let d = t.sub(r, &tp);
        us.push(t.inv(&d));
    }
    us.push(t.zero());
    us
}

/// The 35 Thomae monomial values T[A] of J(C) (4b.1): for each 4-subset
/// A of the 8 branch-point slots containing slot 0 (A and its complement
/// give the same monomial), T[A] = prod (e_j - e_i) over the 6 pairs within
/// A and the 6 pairs within the complement (research/g3_affine_twist_20261121/
/// derive.py: thomae_mono + match). The individual theta constants of J are
/// theta[c]^4 = detA^2 * kappa * T[A_c] — the detA/kappa normalization is
/// characteristic 0 and common to all c, so the RATIOS
/// theta[c]^4 / theta[c']^4 = T[A_c] / T[A_c'] are normalization-free; the
/// vanishing pattern of T is J's own theta-divisor degeneracy data.
pub fn thomae_monos(t: &Tower, us: &[El]) -> Vec<El> {
    assert_eq!(us.len(), 8);
    let mut out = Vec::new();
    // 4-subsets containing 0: enumerate the other 3 slots.
    for a in 1..8 {
        for b in (a + 1)..8 {
            for c in (b + 1)..8 {
                let aset = [0usize, a, b, c];
                let comp: Vec<usize> = (0..8usize).filter(|x| !aset.contains(x)).collect();
                let mut prod = t.one();
                for grp in [aset.to_vec(), comp] {
                    for i in 0..4 {
                        for j in i + 1..4 {
                            let (x, y) = (grp[i], grp[j]);
                            let d = t.sub(&us[y], &us[x]);
                            prod = t.mul(&prod, &d);
                        }
                    }
                }
                out.push(prod);
            }
        }
    }
    out
}

#[cfg(test)]
mod thomae_tests {
    use super::*;
    use std::sync::OnceLock;

    fn tower() -> &'static Tower {
        static T: OnceLock<Tower> = OnceLock::new();
        T.get_or_init(Tower::new)
    }

    #[test]
    fn thomae_monos_compute_and_are_nondegenerate() {
        let t = tower();
        let us = raw_u_values(t, 4);
        assert_eq!(us.len(), 8);
        // The 8 branch values are distinct (f irreducible: one orbit + 0).
        let mut sorted = us.clone();
        sorted.sort();
        let uniq = sorted.windows(2).filter(|w| w[0] != w[1]).count();
        assert_eq!(uniq, 7, "branch values not distinct");
        let monos = thomae_monos(t, &us);
        assert_eq!(monos.len(), 35, "35 Thomae partitions");
        // Non-degeneracy: for the Jacobian label of this instance, no even
        // theta of J vanishes — every monomial must be nonzero. (If this
        // ever fails, J has a vanishing even theta and the label would be
        // the degenerate one.)
        let zeros = monos.iter().filter(|v| t.is_zero(v)).count();
        assert_eq!(zeros, 0, "{zeros} vanishing Thomae monomials");
        // Distinctness (feeds the 4b.1 count question: 36 even characteristics
        // vs 35 monomials). The 35 monomials are products over distinct 12-pair
        // sets; for the frozen instance they should be pairwise distinct, so the
        // 36-vs-35 gap means two J characteristics must share a monomial
        // (theta[c]^4 = theta[c']^4) once the normalization is pinned.
        let mut distinct = 0;
        for i in 0..monos.len() {
            let mut is_new = true;
            for j in 0..i {
                if t.is_zero(&t.sub(&monos[i], &monos[j])) {
                    is_new = false;
                    break;
                }
            }
            if is_new {
                distinct += 1;
            }
        }
        assert_eq!(distinct, 35, "Thomae monomials not all distinct");
    }

    /// The 8 branch values of J(C) form a genuine Frobenius orbit: the 7
    /// finite values (the irreducible septic's roots in orbit order, through
    /// u = 1/(r - t)) are cycled by x -> x^p, and the infinity value (slot 7,
    /// u = 0) is fixed. This is the structural input the kernel's FROB_PERM
    /// and any Frobenius-equivariant characteristic<->monomial correspondence
    /// (4b.1) rely on.
    #[test]
    fn branch_values_frobenius_orbit() {
        let t = tower();
        let us = raw_u_values(t, 4);
        assert!(t.is_zero(&us[7]), "slot 7 is not the infinity value");
        // sigma[i] = the slot whose value is the Frobenius image of us[i].
        let mut sigma = [0usize; 8];
        for i in 0..8 {
            let f = t.pow(&us[i], 47);
            sigma[i] = (0..8)
                .find(|&j| t.is_zero(&t.sub(&f, &us[j])))
                .expect("Frobenius image of a branch value is not a branch value");
        }
        // sigma is a permutation.
        let mut seen = [false; 8];
        for &s in &sigma {
            assert!(!seen[s], "Frobenius not injective on branch values");
            seen[s] = true;
        }
        // Infinity is fixed; the finite values form a single 7-cycle agreeing
        // with the kernel's Weierstrass-index Frobenius.
        assert_eq!(sigma[7], 7, "Frobenius does not fix the infinity branch value");
        let mut orbit = vec![0usize];
        let mut cur = sigma[0];
        while cur != 0 {
            orbit.push(cur);
            cur = sigma[cur];
        }
        assert_eq!(orbit.len(), 7, "finite branch values are not a single 7-cycle");
        assert_eq!(sigma, crate::kernel::FROB_PERM, "Frobenius orbit != kernel FROB_PERM");
    }
}
