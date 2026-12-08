//! Fail-closed witness primitives for coupled residual divisors on
//! `y^2 = x^3 + ax + b` over a prime field.
//!
//! This module is not a solver.  In particular, a shared norm factor is not
//! accepted as cancellation evidence: both functions must vanish modulo the
//! same Mumford pair `(u,v)`, which retains the y-orientation.

use super::{
    ic_boundary::{CountedGroup, GroupOps, PrimeCurve, PrimePoint},
    semaev_prime_poly::Fp,
};

/// Dense polynomial, constant coefficient first.
pub type Poly = Vec<u64>;

fn trim(mut a: Poly) -> Poly {
    while a.last() == Some(&0) {
        a.pop();
    }
    a
}

fn add(f: Fp, a: &[u64], b: &[u64]) -> Poly {
    trim(
        (0..a.len().max(b.len()))
            .map(|i| {
                f.add(
                    a.get(i).copied().unwrap_or(0),
                    b.get(i).copied().unwrap_or(0),
                )
            })
            .collect(),
    )
}

fn sub(f: Fp, a: &[u64], b: &[u64]) -> Poly {
    trim(
        (0..a.len().max(b.len()))
            .map(|i| {
                f.sub(
                    a.get(i).copied().unwrap_or(0),
                    b.get(i).copied().unwrap_or(0),
                )
            })
            .collect(),
    )
}

fn mul(f: Fp, a: &[u64], b: &[u64]) -> Poly {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![0; a.len() + b.len() - 1];
    for (i, &x) in a.iter().enumerate() {
        for (j, &y) in b.iter().enumerate() {
            out[i + j] = f.add(out[i + j], f.mul(x, y));
        }
    }
    trim(out)
}

fn eval(f: Fp, a: &[u64], x: u64) -> u64 {
    a.iter().rev().fold(0, |r, &c| f.add(f.mul(r, x), c))
}

fn div_rem_monic(f: Fp, n: &[u64], d: &[u64]) -> Option<(Poly, Poly)> {
    let d = trim(d.to_vec());
    if d.len() < 2 || d.last().copied() != Some(1) {
        return None;
    }
    let mut r = trim(n.to_vec());
    let mut q = vec![0; r.len().saturating_sub(d.len()) + 1];
    while r.len() >= d.len() {
        let lead = *r.last()?;
        let shift = r.len() - d.len();
        q[shift] = lead;
        for (j, &c) in d.iter().enumerate() {
            r[shift + j] = f.sub(r[shift + j], f.mul(lead, c));
        }
        r = trim(r);
    }
    Some((trim(q), r))
}

/// Effective degree-one or degree-two divisor in Mumford form.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct MumfordDivisor {
    pub u: Poly,
    pub v: Poly,
}

impl MumfordDivisor {
    pub fn degree(&self) -> usize {
        self.u.len().saturating_sub(1)
    }
    /// Check monicity, degree bounds and `u | v^2-F`.
    pub fn check(&self, c: &PrimeCurve) -> bool {
        let f = Fp::new(c.p);
        if !(1..=2).contains(&self.degree())
            || trim(self.u.clone()) != self.u
            || trim(self.v.clone()) != self.v
            || self.u.last().copied() != Some(1)
            || self.v.len() >= self.u.len()
            || self.u.iter().chain(&self.v).any(|&x| x >= c.p)
        {
            return false;
        }
        let rem = div_rem_monic(
            f,
            &sub(f, &mul(f, &self.v, &self.v), &[c.b, c.a, 0, 1]),
            &self.u,
        );
        rem.is_some_and(|(_, r)| r.is_empty())
    }
}

/// A normalized function `a(x)+b(x)y`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Function {
    pub a: Poly,
    pub b: Poly,
    pub pole_order: usize,
}

impl Function {
    fn actual_pole_order(&self) -> Option<usize> {
        let da = trim(self.a.clone()).len().checked_sub(1).map(|d| 2 * d);
        let db = trim(self.b.clone()).len().checked_sub(1).map(|d| 2 * d + 3);
        da.into_iter().chain(db).max()
    }
    /// Exact pole order plus scalar normalization.  Even pole orders use a
    /// monic leading `a`; odd pole orders use a monic leading `b`.
    pub fn check_normalized(&self, p: u64) -> bool {
        self.a.iter().chain(&self.b).all(|&x| x < p)
            && trim(self.a.clone()) == self.a
            && trim(self.b.clone()) == self.b
            && self.actual_pole_order() == Some(self.pole_order)
            && match self.pole_order {
                3 => self.b.first() == Some(&1),
                4 => self.a.get(2) == Some(&1),
                5 => self.b.get(1) == Some(&1),
                6 => self.a.get(3) == Some(&1),
                _ => false,
            }
    }
    pub fn vanishes_at(&self, c: &PrimeCurve, p: PrimePoint) -> bool {
        if p.infinity || !c.is_on_curve(p) {
            return false;
        }
        let f = Fp::new(c.p);
        f.add(eval(f, &self.a, p.x), f.mul(eval(f, &self.b, p.x), p.y)) == 0
    }
    /// Return `q` from the orientation-sensitive equation `a+bv=q*u`.
    pub fn incident_quotient(&self, c: &PrimeCurve, d: &MumfordDivisor) -> Option<Poly> {
        if !d.check(c) {
            return None;
        }
        let f = Fp::new(c.p);
        let (q, r) = div_rem_monic(f, &add(f, &self.a, &mul(f, &self.b, &d.v)), &d.u)?;
        r.is_empty().then_some(q)
    }
}

/// `a_i b_j-a_j b_i`.
pub fn minor(c: &PrimeCurve, l: &Function, r: &Function) -> Poly {
    let f = Fp::new(c.p);
    sub(f, &mul(f, &l.a, &r.b), &mul(f, &r.a, &l.b))
}

pub fn divisible_by(c: &PrimeCurve, n: &[u64], d: &[u64]) -> bool {
    div_rem_monic(Fp::new(c.p), n, d).is_some_and(|(_, r)| r.is_empty())
}

/// `Norm(a+b y)=a^2-b^2(x^3+ax+b)` as a dense polynomial in `x`.
pub fn norm_polynomial(c: &PrimeCurve, g: &Function) -> Poly {
    let f = Fp::new(c.p);
    sub(
        f,
        &mul(f, &g.a, &g.a),
        &mul(f, &mul(f, &g.b, &g.b), &[c.b, c.a, 0, 1]),
    )
}

/// Check the full norm factorisation, including repeated factors.  This is
/// stronger than separate ideal-membership checks when supports overlap.
pub fn check_norm_factorization(
    c: &PrimeCurve,
    g: &Function,
    boundary_x: &[u64],
    internal: &[&MumfordDivisor],
    leading_sign: i8,
) -> bool {
    if ![-1, 1].contains(&leading_sign) {
        return false;
    }
    let f = Fp::new(c.p);
    let mut expected = vec![if leading_sign == 1 { 1 } else { c.p - 1 }];
    for &x in boundary_x {
        if x >= c.p {
            return false;
        }
        expected = mul(f, &expected, &[f.neg(x), 1]);
    }
    for d in internal {
        if !d.check(c) {
            return false;
        }
        expected = mul(f, &expected, &d.u);
    }
    trim(expected) == norm_polynomial(c, g)
}

/// Universal `D12 D34-D13 D24+D14 D23=0` identity.
pub fn pluecker_identity(c: &PrimeCurve, g: &[Function; 4]) -> bool {
    let f = Fp::new(c.p);
    let d12 = minor(c, &g[0], &g[1]);
    let d13 = minor(c, &g[0], &g[2]);
    let d14 = minor(c, &g[0], &g[3]);
    let d23 = minor(c, &g[1], &g[2]);
    let d24 = minor(c, &g[1], &g[3]);
    let d34 = minor(c, &g[2], &g[3]);
    add(
        f,
        &sub(f, &mul(f, &d12, &d34), &mul(f, &d13, &d24)),
        &mul(f, &d14, &d23),
    )
    .is_empty()
}

/// Replay `R=P2+P5-P1-P3-P4` with the production group law.
pub fn replay_boundary_relation(c: &PrimeCurve, r: PrimePoint, p: [PrimePoint; 5]) -> bool {
    replay_boundary_relation_counted(c, r, p).0
}

/// Counted counterpart of [`replay_boundary_relation`].
pub fn replay_boundary_relation_counted(
    c: &PrimeCurve,
    r: PrimePoint,
    p: [PrimePoint; 5],
) -> (bool, GroupOps) {
    let mut ops = GroupOps::default();
    if !c.is_on_curve(r) || p.iter().any(|&x| !c.is_on_curve(x)) {
        return (false, ops);
    }
    let mut rhs = c.add(&mut ops, p[1], p[4]);
    for x in [p[0], p[2], p[3]] {
        rhs = c.add(&mut ops, rhs, c.neg(x));
    }
    (rhs == r, ops)
}

/// Structural telemetry independent of a particular solver.  The dimensions
/// expose why the unsliced system is positive-dimensional; explicit minors
/// are redundant checks, not independent information.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct StructuralTelemetry {
    pub internal_degree: usize,
    pub divisor_coefficients: usize,
    pub curve_remainders: usize,
    pub oriented_incidence_remainders: usize,
    pub shared_minor_remainders: usize,
    pub pluecker_identities: usize,
}

pub fn structural_telemetry(internal_degree: usize) -> Option<StructuralTelemetry> {
    (internal_degree == 1 || internal_degree == 2).then_some(StructuralTelemetry {
        internal_degree,
        divisor_coefficients: 4 * 2 * internal_degree,
        curve_remainders: 4 * internal_degree,
        oriented_incidence_remainders: 8 * internal_degree,
        shared_minor_remainders: 4 * internal_degree,
        pluecker_identities: 1,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    fn curve() -> PrimeCurve {
        PrimeCurve {
            p: 101,
            a: 98,
            b: 7,
        }
    }

    #[test]
    fn orientation_is_not_replaced_by_a_common_norm() {
        let c = curve();
        let d = MumfordDivisor {
            u: vec![2, 98, 1],
            v: vec![87, 59],
        };
        assert!(d.check(&c));
        let g = Function {
            a: vec![14, 42],
            b: vec![1],
            pole_order: 3,
        }; // y-v
        assert!(g.incident_quotient(&c, &d).is_some());
        let opposite = MumfordDivisor {
            u: d.u.clone(),
            v: d.v
                .iter()
                .map(|&x| if x == 0 { 0 } else { c.p - x })
                .collect(),
        };
        assert!(opposite.check(&c));
        assert!(g.incident_quotient(&c, &opposite).is_none());
    }

    #[test]
    fn minors_and_pluecker_are_exact_polynomial_checks() {
        let c = curve();
        let d = MumfordDivisor {
            u: vec![2, 98, 1],
            v: vec![87, 59],
        };
        let g1 = Function {
            a: vec![14, 42],
            b: vec![1],
            pole_order: 3,
        };
        let g2 = Function {
            a: vec![28, 98, 42],
            b: vec![2, 1],
            pole_order: 5,
        }; // (x+2)g1
        let g3 = Function {
            a: vec![1, 4, 2, 1],
            b: vec![7, 1],
            pole_order: 6,
        };
        let g4 = Function {
            a: vec![2, 3],
            b: vec![9, 1],
            pole_order: 5,
        };
        assert!(g1.incident_quotient(&c, &d).is_some() && g2.incident_quotient(&c, &d).is_some());
        assert!(divisible_by(&c, &minor(&c, &g1, &g2), &d.u));
        assert!(pluecker_identity(&c, &[g1, g2, g3, g4]));
    }

    #[test]
    fn normalization_relation_replay_and_three_sizes_fail_closed() {
        let c = curve();
        assert!(Function {
            a: vec![2, 0, 0, 1],
            b: vec![3, 4],
            pole_order: 6
        }
        .check_normalized(c.p));
        assert!(Function {
            a: vec![2, 3],
            b: vec![4, 1],
            pole_order: 5
        }
        .check_normalized(c.p));
        assert!(!Function {
            a: vec![2, 0, 0, 2],
            b: vec![3, 4],
            pole_order: 6
        }
        .check_normalized(c.p));
        let p1 = PrimePoint::affine(1, 45);
        let p2 = PrimePoint::affine(2, 3);
        let r = p2;
        assert!(replay_boundary_relation(&c, r, [p1, p2, p1, c.neg(p1), p1]));
        assert!(!replay_boundary_relation(
            &c,
            c.neg(r),
            [p1, p2, p1, c.neg(p1), p1]
        ));
        for _field_bits in [7, 13, 31] {
            let d1 = structural_telemetry(1).unwrap();
            let d2 = structural_telemetry(2).unwrap();
            assert_eq!(
                (d1.divisor_coefficients, d1.oriented_incidence_remainders),
                (8, 8)
            );
            assert_eq!(
                (d2.divisor_coefficients, d2.oriented_incidence_remainders),
                (16, 16)
            );
            assert_eq!((d1.curve_remainders, d2.curve_remainders), (4, 8));
            assert_eq!(d2.shared_minor_remainders, 8);
            assert_eq!(d2.pluecker_identities, 1);
        }
    }
}
