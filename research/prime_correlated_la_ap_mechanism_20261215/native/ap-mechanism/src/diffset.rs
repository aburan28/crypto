//! The difference set `D = { ±P ± P' : P, P' ∈ V }` (all signed pair sums, `P = P'` included) of the
//! factor base and its pair hash.
//!
//! Because the harvest identifies `R` and `−R` (rows are normalized to a leading `+1`), `D` is the set of
//! signed pair sums of the factor base and is symmetric: `T ∈ D ⇔ −T ∈ D`. Membership is tested through the
//! x-coordinate, since two points share an x-coordinate iff they are equal up to sign (`lean/ApMechanism.lean`,
//! `consecutive_same_sign_needs_diff`: consecutive targets can share a factor-base point with the same sign
//! only if `T ∈ D`).
use crate::ec::{Curve, Pt};
use std::collections::HashSet;

pub struct DiffSet {
    /// x-coordinates of all `±P ∓ P'`
    pub xs: HashSet<u64>,
    pub adds: u64,
    pub muls: u64,
    pub invs: u64,
}

impl DiffSet {
    /// Build the pair hash: every ordered pair `(P, P')` (including `P = P'`) contributes `x(P − P')`
    /// (`O` is skipped) and `x(P + P')` (`P + P'` is `P − (−P')`, and `−P'` is in `±V`). `n_cols²`
    /// additions.
    pub fn build(c: &Curve, fb: &[Pt]) -> DiffSet {
        c.reset_counters();
        let mut xs: HashSet<u64> = HashSet::with_capacity(fb.len() * fb.len());
        for &p in fb.iter() {
            for &q in fb.iter() {
                // the diagonal is included: T = 2P (P' = −P, both in ±V) is a signed pair sum too; the
                // point at infinity (P − P) is skipped by the `Pt::Aff` match below
                for s in [c.neg(q), q] {
                    if let Pt::Aff(x, _) = c.add(p, s) {
                        xs.insert(x);
                    }
                }
            }
        }
        let (adds, muls, invs) = c.counters();
        DiffSet { xs, adds, muls, invs }
    }
    /// `T ∈ D`, by x-coordinate.
    pub fn contains(&self, c: &Curve, t: Pt) -> bool {
        match t {
            Pt::Inf => false,
            Pt::Aff(x, _) => self.xs.contains(&(x % c.p)),
        }
    }
    /// `p_tin = |D_x| / ((r − 1)/2)`: the probability that a uniform nonzero point's ±class lies in `D`.
    /// There are exactly `(r − 1)/2` such classes (one per x-coordinate carrying a point) and every
    /// element of `D_x` carries one, so this is the fraction of classes covered.
    pub fn p_tin(&self, r: u64) -> f64 {
        assert!(r % 2 == 1);
        self.xs.len() as f64 / ((r - 1) as f64 / 2.0)
    }
}

/// #{ u ∈ ±V : u + T ∈ ±V } — the number of signed factor-base points whose successor along `T` is in
/// the base (the lag-1 linking density). Positive iff `T ∈ D`.
pub fn k1_linkable(c: &Curve, fb: &[Pt], t: Pt) -> usize {
    let mut xset: HashSet<u64> = HashSet::with_capacity(fb.len());
    for &p in fb {
        if let Pt::Aff(x, _) = p {
            xset.insert(x);
        }
    }
    let mut n = 0usize;
    for &p in fb {
        for u in [p, c.neg(p)] {
            if let Pt::Aff(x, _) = c.add(u, t) {
                if xset.contains(&x) {
                    n += 1;
                }
            }
        }
    }
    n
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::harvest::build_fb;
    use crate::ec::{find_curve, generator};

    #[test]
    fn diffset_is_symmetric_and_contains_the_built_pairs() {
        let p = 16381u64;
        let (b, r) = find_curve(p);
        let c = Curve::new(p, 3, b, r);
        let g = generator(&c);
        let fb = build_fb(&c, 160);
        let d = DiffSet::build(&c, &fb);
        assert!(d.contains(&c, c.add(fb[3], c.neg(fb[7]))));
        assert!(d.contains(&c, c.add(fb[7], c.neg(fb[3]))));
        assert!(d.contains(&c, c.add(fb[3], fb[7])));
        assert!(d.contains(&c, c.add(c.neg(fb[3]), fb[7])));
        // a point is in D iff its negative is
        let t = c.add(fb[3], c.neg(fb[7]));
        assert_eq!(d.contains(&c, t), d.contains(&c, c.neg(t)));
        // |D_x| <= n² and p_tin <= 1 (there are only (r − 1)/2 ±classes)
        assert!(d.xs.len() <= 160 * 160);
        assert!(d.xs.len() <= 16492 / 2);
        assert!(d.p_tin(16493) <= 1.0);
        assert!(d.p_tin(p) <= 1.0);
        // a random point far from the base: negative class test is the same as the positive one
        let far = c.mul(12345, g);
        assert_eq!(d.contains(&c, far), d.contains(&c, c.neg(far)));
    }

    #[test]
    fn k1_linkable_matches_membership() {
        let p = 16381u64;
        let (b, r) = find_curve(p);
        let c = Curve::new(p, 3, b, r);
        let g = generator(&c);
        let fb = build_fb(&c, 160);
        let d = DiffSet::build(&c, &fb);
        // walk a few multiples of G: membership in D must agree with k1_linkable > 0
        let mut agree = 0;
        for k in 1..400u64 {
            let t = c.mul(k, g);
            assert_eq!(d.contains(&c, t), k1_linkable(&c, &fb, t) > 0, "k={}", k);
            agree += 1;
        }
        assert_eq!(agree, 399);
    }
}
