//! Bielliptic genus-2 curves and their two elliptic quotients, with the
//! induced maps on Jacobians evaluated on **arbitrary** reduced divisors.
//!
//! ```text
//!   C : y² = F(x²),   F(X) = c0 + c1 X + c2 X² + c3 X³,  F squarefree, c0·c3 ≠ 0
//!   φ1 : C → E1 : Y² = F(X),          (x, y) ↦ (x², y)
//!   φ2 : C → E2 : Y² = X³ F(1/X),     (x, y) ↦ (1/x², y/x³)
//! ```
//!
//! The Jacobian is handled by [`crate::cryptanalysis::genus2_fp`] on the
//! imaginary (quintic) model obtained by sending a rational Weierstrass point
//! `(x0, 0)` to infinity: `t = 1/(x − x0)`, `Y' = y·t³`,
//! `g(t) = t⁶ f(x0 + 1/t)`, `deg g = 5`, with `∞_C ↔ (x0, 0)`.
//!
//! Push-forward `φ_*` of a reduced class `D = Σ P_j − deg(u)·∞_C` is
//! `Σ φ(P_j) − deg(u)·φ(∞_C)`, evaluated by splitting `u` over `F_{p²}`
//! (so non-split divisors are covered) and asserting the sum is rational.
//! Pull-back `φ^*([Q − O]) = [P₊ + P₋ − 2∞_C]` because `φ^*(O)` is a pair of
//! hyperelliptic conjugates (the two points over `x = ∞` for `φ1`, over
//! `x = 0` for `φ2`), whose class equals `2∞_C`.
//!
//! The elliptic curves are stored in the monic model
//! `y'² = x'³ + a2 x'² + a4 x' + a6` via `(X, Y) ↦ (lc·X, lc·Y)`, `lc` the
//! leading coefficient of the cubic.

use super::ec::{Curve, Pt};
use super::field::{Fp, F2};
use crate::cryptanalysis::genus2_fp::{Divisor, Genus2Curve};
use crate::prime_hyperelliptic::{
    prime_proof_status, PrimeProofStatus, PSI13_EXCLUSIVE_BOUND_DECIMAL,
};
use num_bigint::BigUint;
use num_traits::{One, ToPrimitive, Zero};
use std::fmt;

fn add_mod(left: &BigUint, right: &BigUint, p: &BigUint) -> BigUint {
    (left + right) % p
}

fn sub_mod(left: &BigUint, right: &BigUint, p: &BigUint) -> BigUint {
    if left >= right {
        (left - right) % p
    } else {
        (p - ((right - left) % p)) % p
    }
}

fn mul_mod(left: &BigUint, right: &BigUint, p: &BigUint) -> BigUint {
    (left * right) % p
}

fn cubic_discriminant_mod(p: &BigUint, a2: &BigUint, a4: &BigUint, a6: &BigUint) -> BigUint {
    // disc(x^3+a2*x^2+a4*x+a6)
    //   = a2^2*a4^2 - 4*a4^3 - 4*a2^3*a6 - 27*a6^2 + 18*a2*a4*a6.
    let four = BigUint::from(4u32);
    let eighteen = BigUint::from(18u32);
    let twenty_seven = BigUint::from(27u32);
    let a2_sq = mul_mod(a2, a2, p);
    let a4_sq = mul_mod(a4, a4, p);
    let a2_cube = mul_mod(&a2_sq, a2, p);
    let a4_cube = mul_mod(&a4_sq, a4, p);
    let a6_sq = mul_mod(a6, a6, p);
    let positive = add_mod(
        &mul_mod(&a2_sq, &a4_sq, p),
        &mul_mod(&eighteen, &mul_mod(a2, &mul_mod(a4, a6, p), p), p),
        p,
    );
    let negative = add_mod(
        &add_mod(
            &mul_mod(&four, &a4_cube, p),
            &mul_mod(&four, &mul_mod(&a2_cube, a6, p), p),
            p,
        ),
        &mul_mod(&twenty_seven, &a6_sq, p),
        p,
    );
    sub_mod(&positive, &negative, p)
}

/// Expand a monic or nonmonic cubic `F` after the translation `T -> T+c`.
///
/// This word-sized helper is retained for the bounded transfer atlas.  Public
/// sweep records use [`CompanionQuotientGeometry`] so their exact coefficients
/// are not limited by the older `u64` runtime.
pub(super) fn shift_cubic(k: &Fp, f: [u64; 4], c: u64) -> [u64; 4] {
    let [c0, c1, c2, c3] = f;
    let mul = |a, b| k.mul(a, b);
    let g3 = c3;
    let g2 = k.add(c2, mul(3, mul(c3, c)));
    let g1 = k.add(k.add(c1, mul(2, mul(c2, c))), mul(3, mul(c3, mul(c, c))));
    let g0 = k.add(
        k.add(c0, mul(c1, c)),
        k.add(mul(c2, mul(c, c)), mul(c3, mul(c, mul(c, c)))),
    );
    [g0, g1, g2, g3]
}

/// Exact same-field geometry of the complementary quotient of the shifted
/// genus-two cover used by `prime_quadratic_pullback_v1`.
///
/// For `E: y^2=x^3+a*x+b` and a shift `c`, write
///
/// ```text
/// G(T) = (T+c)^3 + a*(T+c) + b
///      = g0 + g1*T + g2*T^2 + T^3.
/// C_c  : v^2 = G(u^2).
/// ```
///
/// Besides the primary quotient `(u,v) -> (u^2+c,v)` to `E`, the same source
/// has the degree-two quotient
///
/// ```text
/// E2 : w^2 = z^3 + g1*z^2 + g2*g0*z + g0^2,
/// pi2(u,v) = (g0/u^2, g0*v/u^3).
/// ```
///
/// This record certifies equations and field of definition only.  It does not
/// turn the natural zero cross-composite into a subgroup transfer.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct CompanionQuotientGeometry {
    p: BigUint,
    target_a: BigUint,
    target_b: BigUint,
    shift: BigUint,
    shifted_cubic: [BigUint; 4],
    companion: [BigUint; 3],
}

/// Checked-geometry refusal for [`CompanionQuotientGeometry`].
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum CompanionQuotientGeometryError {
    UnsupportedCharacteristic,
    CompositeModulus,
    UnsupportedPrimalityProofRange {
        exclusive_upper_bound_decimal: &'static str,
    },
    NonCanonicalCoefficient {
        coefficient: &'static str,
    },
    SingularTarget,
    ZeroShiftedConstant,
    SingularCompanion,
    ConstructionIdentityMismatch,
}

impl fmt::Display for CompanionQuotientGeometryError {
    fn fmt(&self, out: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::UnsupportedCharacteristic => {
                write!(
                    out,
                    "companion quotient requires characteristic greater than three"
                )
            }
            Self::CompositeModulus => {
                write!(out, "companion quotient modulus is composite")
            }
            Self::UnsupportedPrimalityProofRange {
                exclusive_upper_bound_decimal,
            } => write!(
                out,
                "companion quotient modulus lacks an accepted primality proof at or above {exclusive_upper_bound_decimal}"
            ),
            Self::NonCanonicalCoefficient { coefficient } => {
                write!(
                    out,
                    "companion quotient coefficient {coefficient} is not canonical"
                )
            }
            Self::SingularTarget => write!(out, "short-Weierstrass target is singular"),
            Self::ZeroShiftedConstant => write!(
                out,
                "shifted cubic constant is zero, so the reciprocal quotient formula degenerates"
            ),
            Self::SingularCompanion => write!(out, "companion elliptic quotient is singular"),
            Self::ConstructionIdentityMismatch => {
                write!(
                    out,
                    "companion quotient cleared-denominator identity failed"
                )
            }
        }
    }
}

impl std::error::Error for CompanionQuotientGeometryError {}

impl CompanionQuotientGeometry {
    pub fn try_new(
        p: BigUint,
        target_a: BigUint,
        target_b: BigUint,
        shift: BigUint,
    ) -> Result<Self, CompanionQuotientGeometryError> {
        if p <= BigUint::from(3u32) {
            return Err(CompanionQuotientGeometryError::UnsupportedCharacteristic);
        }
        match prime_proof_status(&p) {
            PrimeProofStatus::ProvedU64 | PrimeProofStatus::ProvedPsi13 => {}
            PrimeProofStatus::Composite => {
                return Err(CompanionQuotientGeometryError::CompositeModulus);
            }
            PrimeProofStatus::UnsupportedWithoutPrimalityCertificate => {
                return Err(
                    CompanionQuotientGeometryError::UnsupportedPrimalityProofRange {
                        exclusive_upper_bound_decimal: PSI13_EXCLUSIVE_BOUND_DECIMAL,
                    },
                );
            }
        }
        for (coefficient, value) in [("a", &target_a), ("b", &target_b), ("shift", &shift)] {
            if value >= &p {
                return Err(CompanionQuotientGeometryError::NonCanonicalCoefficient {
                    coefficient,
                });
            }
        }
        if cubic_discriminant_mod(&p, &BigUint::zero(), &target_a, &target_b).is_zero() {
            return Err(CompanionQuotientGeometryError::SingularTarget);
        }

        let shift_sq = mul_mod(&shift, &shift, &p);
        let shift_cube = mul_mod(&shift_sq, &shift, &p);
        let g0 = add_mod(
            &add_mod(&shift_cube, &mul_mod(&target_a, &shift, &p), &p),
            &target_b,
            &p,
        );
        if g0.is_zero() {
            return Err(CompanionQuotientGeometryError::ZeroShiftedConstant);
        }
        let three = BigUint::from(3u32);
        let g1 = add_mod(&mul_mod(&three, &shift_sq, &p), &target_a, &p);
        let g2 = mul_mod(&three, &shift, &p);
        let companion_a4 = mul_mod(&g2, &g0, &p);
        let companion_a6 = mul_mod(&g0, &g0, &p);
        if cubic_discriminant_mod(&p, &g1, &companion_a4, &companion_a6).is_zero() {
            return Err(CompanionQuotientGeometryError::SingularCompanion);
        }
        let geometry = Self {
            p,
            target_a,
            target_b,
            shift,
            shifted_cubic: [g0, g1.clone(), g2, BigUint::one()],
            companion: [g1, companion_a4, companion_a6],
        };
        if !geometry.validates_identities() {
            return Err(CompanionQuotientGeometryError::ConstructionIdentityMismatch);
        }
        Ok(geometry)
    }

    pub fn characteristic(&self) -> &BigUint {
        &self.p
    }

    pub fn target_a(&self) -> &BigUint {
        &self.target_a
    }

    pub fn target_b(&self) -> &BigUint {
        &self.target_b
    }

    pub fn shift(&self) -> &BigUint {
        &self.shift
    }

    /// Ascending coefficients `[g0,g1,g2,1]` of `G(T)`.
    pub fn shifted_cubic(&self) -> &[BigUint; 4] {
        &self.shifted_cubic
    }

    /// `[a2,a4,a6]` for `w^2=z^3+a2*z^2+a4*z+a6`.
    pub fn companion_coefficients(&self) -> &[BigUint; 3] {
        &self.companion
    }

    /// Ascending coefficients of `G(u^2)`.
    pub fn source_sextic_coefficients(&self) -> [BigUint; 7] {
        [
            self.shifted_cubic[0].clone(),
            BigUint::zero(),
            self.shifted_cubic[1].clone(),
            BigUint::zero(),
            self.shifted_cubic[2].clone(),
            BigUint::zero(),
            BigUint::one(),
        ]
    }

    /// Word-sized coefficients accepted by the older quintic-conversion
    /// backend, when every coefficient fits.
    pub fn shifted_cubic_u64(&self) -> Option<[u64; 4]> {
        Some([
            self.shifted_cubic[0].to_u64()?,
            self.shifted_cubic[1].to_u64()?,
            self.shifted_cubic[2].to_u64()?,
            self.shifted_cubic[3].to_u64()?,
        ])
    }

    /// Recheck both polynomial substitutions and both nonsingularity facts.
    pub fn validates_identities(&self) -> bool {
        let Ok(rebuilt) = Self::try_new_unchecked(
            self.p.clone(),
            self.target_a.clone(),
            self.target_b.clone(),
            self.shift.clone(),
        ) else {
            return false;
        };
        if rebuilt.shifted_cubic != self.shifted_cubic || rebuilt.companion != self.companion {
            return false;
        }
        let g0_sq = mul_mod(&self.shifted_cubic[0], &self.shifted_cubic[0], &self.p);
        let cleared_from_source = self
            .shifted_cubic
            .each_ref()
            .map(|coefficient| mul_mod(&g0_sq, coefficient, &self.p));
        let cleared_from_companion = [
            mul_mod(&self.companion[2], &self.shifted_cubic[0], &self.p),
            mul_mod(&self.companion[0], &g0_sq, &self.p),
            mul_mod(&self.companion[1], &self.shifted_cubic[0], &self.p),
            g0_sq,
        ];
        cleared_from_source == cleared_from_companion
            && !cubic_discriminant_mod(&self.p, &BigUint::zero(), &self.target_a, &self.target_b)
                .is_zero()
            && !cubic_discriminant_mod(
                &self.p,
                &self.companion[0],
                &self.companion[1],
                &self.companion[2],
            )
            .is_zero()
    }

    fn try_new_unchecked(
        p: BigUint,
        target_a: BigUint,
        target_b: BigUint,
        shift: BigUint,
    ) -> Result<Self, CompanionQuotientGeometryError> {
        if p <= BigUint::from(3u32) || target_a >= p || target_b >= p || shift >= p {
            return Err(CompanionQuotientGeometryError::ConstructionIdentityMismatch);
        }
        let shift_sq = mul_mod(&shift, &shift, &p);
        let shift_cube = mul_mod(&shift_sq, &shift, &p);
        let g0 = add_mod(
            &add_mod(&shift_cube, &mul_mod(&target_a, &shift, &p), &p),
            &target_b,
            &p,
        );
        if g0.is_zero() {
            return Err(CompanionQuotientGeometryError::ZeroShiftedConstant);
        }
        let g1 = add_mod(&mul_mod(&BigUint::from(3u32), &shift_sq, &p), &target_a, &p);
        let g2 = mul_mod(&BigUint::from(3u32), &shift, &p);
        let companion_a4 = mul_mod(&g2, &g0, &p);
        let companion_a6 = mul_mod(&g0, &g0, &p);
        Ok(Self {
            p,
            target_a,
            target_b,
            shift,
            shifted_cubic: [g0, g1.clone(), g2, BigUint::one()],
            companion: [g1, companion_a4, companion_a6],
        })
    }
}

/// Which elliptic quotient.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, serde::Serialize)]
pub enum Quotient {
    E1,
    E2,
}

fn e2_zero_branch_preimages(
    k: &Fp,
    leading_coefficient: u64,
    target_y: F2,
) -> [Option<(F2, F2)>; 2] {
    let source_y = k.mul2(target_y, k.e(k.inv(leading_coefficient)));
    [Some((F2::ZERO, source_y)), Some((F2::ZERO, source_y))]
}

fn e2_zero_branch_image(k: &Fp, leading_coefficient: u64, source_y: F2) -> Pt {
    Some((F2::ZERO, k.mul2(k.e(leading_coefficient), source_y)))
}

/// A bielliptic genus-2 curve with both quotient maps.
#[derive(Clone, Debug)]
pub struct Bielliptic {
    pub k: Fp,
    /// `F` coefficients `c0..c3`.
    pub c: [u64; 4],
    /// The rational Weierstrass point sent to infinity.
    pub x0: u64,
    /// Quintic model `Y'² = g(t)`.
    pub jac: Genus2Curve,
    pub e1: Curve,
    pub e2: Curve,
}

/// Why a bielliptic curve was refused.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum BiellipticError {
    Field,
    Degenerate,
    NotSquarefree,
    NoRationalWeierstrassPoint,
    Genus2(String),
}

fn poly_mul(k: &Fp, a: &[u64], b: &[u64]) -> Vec<u64> {
    let mut c = vec![0u64; a.len() + b.len() - 1];
    for (i, &x) in a.iter().enumerate() {
        for (j, &y) in b.iter().enumerate() {
            c[i + j] = k.add(c[i + j], k.mul(x, y));
        }
    }
    c
}

impl Bielliptic {
    /// The curve for `F = c0 + c1 X + c2 X² + c3 X³` over `F_p`.
    pub fn new(p: u64, c: [u64; 4]) -> Result<Bielliptic, BiellipticError> {
        let k = Fp::new(p).ok_or(BiellipticError::Field)?;
        let c = c.map(|v| v % p);
        if c[0] == 0 || c[3] == 0 {
            return Err(BiellipticError::Degenerate);
        }
        // Monic quotient models (also checks F squarefree: disc ≠ 0).
        let e1 = Curve::new(k, c[2], k.mul(c[1], c[3]), k.mul(c[0], k.mul(c[3], c[3])))
            .ok_or(BiellipticError::NotSquarefree)?;
        let e2 = Curve::new(k, c[1], k.mul(c[2], c[0]), k.mul(c[3], k.mul(c[0], c[0])))
            .ok_or(BiellipticError::NotSquarefree)?;
        // A rational root x0 of f(x) = F(x²): a root X0 of F that is a nonzero square.
        let fx = |x: u64| {
            let x2 = k.mul(x, x);
            let mut r = c[3];
            for i in (0..3).rev() {
                r = k.add(k.mul(r, x2), c[i]);
            }
            r
        };
        let x0 = (1..p)
            .find(|&x| fx(x) == 0)
            .ok_or(BiellipticError::NoRationalWeierstrassPoint)?;
        // f(x) coefficients (degree 6).
        let f = [c[0], 0, c[1], 0, c[2], 0, c[3]];
        // g(t) = Σ_j f_j (x0 t + 1)^j t^{6−j}
        let mut g = [0u64; 7];
        let lin = [1u64, x0];
        let mut powj: Vec<u64> = vec![1];
        for (j, &fj) in f.iter().enumerate() {
            if j > 0 {
                powj = poly_mul(&k, &powj, &lin);
            }
            for (i, &a) in powj.iter().enumerate() {
                let d = i + 6 - j;
                g[d] = k.add(g[d], k.mul(fj, a));
            }
        }
        assert_eq!(g[6], 0, "x0 is a root of f");
        let jac = Genus2Curve::new(p, [g[0], g[1], g[2], g[3], g[4], g[5]])
            .map_err(|e| BiellipticError::Genus2(e.to_string()))?;
        Ok(Bielliptic {
            k,
            c,
            x0,
            jac,
            e1,
            e2,
        })
    }

    pub fn curve(&self, q: Quotient) -> &Curve {
        match q {
            Quotient::E1 => &self.e1,
            Quotient::E2 => &self.e2,
        }
    }

    /// Leading coefficient used to make the quotient's cubic monic.
    fn lc(&self, q: Quotient) -> u64 {
        match q {
            Quotient::E1 => self.c[3],
            Quotient::E2 => self.c[0],
        }
    }

    /// `g(t)` on `F_{p²}`.
    fn g_at(&self, t: F2) -> F2 {
        let k = &self.k;
        let f = self.jac.f();
        let mut r = F2::ZERO;
        for i in (0..6).rev() {
            r = k.add2(k.mul2(r, t), k.e(f[i]));
        }
        r
    }

    /// Image of the affine quintic point `(t, Y')` on the monic quotient.
    fn phi(&self, q: Quotient, t: F2, yq: F2) -> Pt {
        let k = &self.k;
        let lc = k.e(self.lc(q));
        match q {
            Quotient::E1 => {
                if t.is_zero() {
                    return None; // x = ∞
                }
                let ti = k.inv2(t);
                let x = k.add2(k.e(self.x0), ti);
                let y = k.mul2(yq, k.mul2(ti, k.sqr2(ti)));
                Some((k.mul2(lc, k.sqr2(x)), k.mul2(lc, y)))
            }
            Quotient::E2 => {
                if t.is_zero() {
                    return e2_zero_branch_image(k, self.c[0], yq);
                }
                let w = k.add2(k.mul2(k.e(self.x0), t), F2::ONE); // x0 t + 1 = x·t
                if w.is_zero() {
                    return None; // x = 0
                }
                let wi = k.inv2(w);
                let x = k.mul2(k.sqr2(t), k.sqr2(wi));
                let y = k.mul2(yq, k.mul2(wi, k.sqr2(wi)));
                Some((k.mul2(lc, x), k.mul2(lc, y)))
            }
        }
    }

    /// Image of `∞_C = (x0, 0)` (a 2-torsion point).
    fn phi_inf(&self, q: Quotient) -> Pt {
        let k = &self.k;
        let x02 = k.mul(self.x0, self.x0);
        let x = match q {
            Quotient::E1 => k.mul(self.c[3], x02),
            Quotient::E2 => k.mul(self.c[0], k.inv(x02)),
        };
        Some((F2::base(x), F2::ZERO))
    }

    /// `φ_*(D)` for any reduced class `D ∈ J(C)(F_p)`.
    pub fn push(&self, q: Quotient, d: &Divisor) -> Pt {
        let k = &self.k;
        let e = self.curve(q);
        let u = d.u_coeffs();
        let v = d.v_coeffs();
        let veval = |t: F2| {
            let mut r = F2::ZERO;
            for &c in v.iter().rev() {
                r = k.add2(k.mul2(r, t), k.e(c));
            }
            r
        };
        let mut acc: Pt = None;
        for t in k.roots_deg_le2(&u) {
            acc = e.add(&acc, &self.phi(q, t, veval(t)));
        }
        if d.degree() % 2 == 1 {
            acc = e.add(&acc, &self.phi_inf(q)); // −T = T for 2-torsion
        }
        assert!(
            Curve::rational(&acc),
            "push-forward of a rational class is rational"
        );
        acc
    }

    /// The two preimages `(t, Y')` of an affine quotient point, `None` for
    /// a preimage at `∞_C`.
    fn preimages(&self, q: Quotient, pt: (F2, F2)) -> [Option<(F2, F2)>; 2] {
        let k = &self.k;
        let lci = k.e(k.inv(self.lc(q)));
        let (xm, ym) = (k.mul2(pt.0, lci), k.mul2(pt.1, lci)); // model (X, Y)
        let mut out = [None, None];
        match q {
            Quotient::E1 => {
                // x² = X, y = Y
                let s = k.sqrt2(xm).expect("F_p elements are squares in F_p²");
                for (i, x) in [s, k.neg2(s)].into_iter().enumerate() {
                    let dx = k.sub2(x, k.e(self.x0));
                    if dx.is_zero() {
                        continue; // ∞_C
                    }
                    let t = k.inv2(dx);
                    out[i] = Some((t, k.mul2(ym, k.mul2(t, k.sqr2(t)))));
                }
            }
            Quotient::E2 => {
                // x² = 1/X, y = Y x³.  X = 0 is a branch point: each target
                // sign Y has the repeated source preimage
                // (t,Y')=(0,Y/lc) in the monic target coordinates.
                if xm.is_zero() {
                    out = e2_zero_branch_preimages(k, self.c[0], pt.1);
                } else {
                    let s = k.sqrt2(k.inv2(xm)).expect("square in F_p²");
                    for (i, x) in [s, k.neg2(s)].into_iter().enumerate() {
                        let dx = k.sub2(x, k.e(self.x0));
                        if dx.is_zero() {
                            continue;
                        }
                        let t = k.inv2(dx);
                        let y = k.mul2(ym, k.mul2(x, k.sqr2(x)));
                        out[i] = Some((t, k.mul2(y, k.mul2(t, k.sqr2(t)))));
                    }
                }
            }
        }
        out
    }

    /// Whether the fiber `φ⁻¹(pt)` is generic: `pt` affine, unramified, with
    /// two distinct affine preimages, neither at `∞_C`. On this locus `pull`
    /// returns the full degree-2 class and `φ_*φ^* = [2]` holds exactly. The
    /// complement is the ramification locus (`X = 0, ∞`, or a preimage at
    /// `∞_C`).  It is finite but must be handled explicitly: subgroup order
    /// alone does not exclude a point from it.
    pub fn fiber_generic(&self, q: Quotient, pt: &Pt) -> bool {
        match pt {
            None => false,
            Some(v) => match self.preimages(q, *v) {
                [Some((t1, _)), Some((t2, _))] => t1 != t2,
                _ => false,
            },
        }
    }

    /// `φ^*([Q − O])` as a reduced class in `J(C)(F_p)`.
    pub fn pull(&self, q: Quotient, pt: &Pt) -> Divisor {
        let k = &self.k;
        let pt = match pt {
            None => return Divisor::IDENTITY,
            Some(v) => *v,
        };
        let pre = self.preimages(q, pt);
        let (u, v): (Vec<F2>, Vec<F2>) = match pre {
            [None, None] => return Divisor::IDENTITY,
            [Some((t, y)), None] | [None, Some((t, y))] => (vec![k.neg2(t), F2::ONE], vec![y]),
            [Some((t1, y1)), Some((t2, y2))] => {
                if t1 == t2 {
                    if k.add2(y1, y2).is_zero() && !y1.is_zero() {
                        return Divisor::IDENTITY; // conjugate pair
                    }
                    // Double point: tangent interpolation v(t1)=y1, v'(t1)=g'(t1)/(2 y1).
                    let gp = self.g_deriv_at(t1);
                    let m = k.mul2(gp, k.inv2(k.add2(y1, y1)));
                    let v0 = k.sub2(y1, k.mul2(m, t1));
                    let u1 = k.neg2(k.add2(t1, t1));
                    (vec![k.sqr2(t1), u1, F2::ONE], vec![v0, m])
                } else {
                    let m = k.mul2(k.sub2(y2, y1), k.inv2(k.sub2(t2, t1)));
                    let v0 = k.sub2(y1, k.mul2(m, t1));
                    (
                        vec![k.mul2(t1, t2), k.neg2(k.add2(t1, t2)), F2::ONE],
                        vec![v0, m],
                    )
                }
            }
        };
        assert!(
            u.iter().chain(v.iter()).all(|c| c.in_base()),
            "pull-back of a rational point has rational Mumford coefficients"
        );
        let u: Vec<u64> = u.iter().map(|c| c.a).collect();
        let v: Vec<u64> = v.iter().map(|c| c.a).collect();
        // genus2_fp validates u | g − v²; a monic deg-2 u may still need reduction
        // when deg v ≥ deg u is impossible here (deg v ≤ 1 < 2).
        self.jac
            .divisor(&u, &v)
            .expect("pull-back Mumford pair is valid on the quintic model")
    }

    fn g_deriv_at(&self, t: F2) -> F2 {
        let k = &self.k;
        let f = self.jac.f();
        let mut r = F2::ZERO;
        for i in (1..6).rev() {
            r = k.add2(k.mul2(r, t), k.e(k.mul(i as u64, f[i])));
        }
        r
    }

    /// Sanity: `g(t) = Y'²` at an affine quintic point.
    pub fn on_quintic(&self, t: F2, y: F2) -> bool {
        self.k.sqr2(y) == self.g_at(t)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, SeedableRng};

    #[test]
    fn checked_companion_geometry_replays_both_quotient_equations() {
        let geometry = CompanionQuotientGeometry::try_new(
            BigUint::from(101u32),
            BigUint::zero(),
            BigUint::from(2u32),
            BigUint::zero(),
        )
        .unwrap();
        assert_eq!(
            geometry.shifted_cubic(),
            &[
                BigUint::from(2u32),
                BigUint::zero(),
                BigUint::zero(),
                BigUint::one(),
            ]
        );
        assert_eq!(
            geometry.companion_coefficients(),
            &[BigUint::zero(), BigUint::zero(), BigUint::from(4u32),]
        );
        assert_eq!(
            geometry.source_sextic_coefficients(),
            [
                BigUint::from(2u32),
                BigUint::zero(),
                BigUint::zero(),
                BigUint::zero(),
                BigUint::zero(),
                BigUint::zero(),
                BigUint::one(),
            ]
        );
        assert!(geometry.validates_identities());

        let mut changed = geometry.clone();
        changed.companion[2] = BigUint::from(5u32);
        assert!(!changed.validates_identities());
    }

    #[test]
    fn checked_companion_geometry_rejects_degenerate_reciprocal_chart() {
        assert_eq!(
            CompanionQuotientGeometry::try_new(
                BigUint::from(5u32),
                BigUint::zero(),
                BigUint::one(),
                BigUint::from(4u32),
            )
            .unwrap_err(),
            CompanionQuotientGeometryError::ZeroShiftedConstant
        );
    }

    #[test]
    fn checked_companion_geometry_requires_an_admitted_prime_field() {
        assert_eq!(
            CompanionQuotientGeometry::try_new(
                BigUint::from(15u32),
                BigUint::one(),
                BigUint::one(),
                BigUint::zero(),
            )
            .unwrap_err(),
            CompanionQuotientGeometryError::CompositeModulus
        );

        let unsupported = BigUint::parse_bytes(b"3317044064679887385962123", 10).unwrap();
        assert_eq!(
            CompanionQuotientGeometry::try_new(
                unsupported,
                BigUint::one(),
                BigUint::one(),
                BigUint::zero(),
            )
            .unwrap_err(),
            CompanionQuotientGeometryError::UnsupportedPrimalityProofRange {
                exclusive_upper_bound_decimal: PSI13_EXCLUSIVE_BOUND_DECIMAL,
            }
        );
    }

    #[test]
    fn nontrivial_shift_substitution_and_infinity_images_are_exact() {
        let geometry = CompanionQuotientGeometry::try_new(
            BigUint::from(101u32),
            BigUint::from(2u32),
            BigUint::from(3u32),
            BigUint::from(4u32),
        )
        .unwrap();
        assert_eq!(
            geometry.shifted_cubic(),
            &[
                BigUint::from(75u32),
                BigUint::from(50u32),
                BigUint::from(12u32),
                BigUint::one(),
            ]
        );
        assert_eq!(
            geometry.companion_coefficients(),
            &[
                BigUint::from(50u32),
                BigUint::from(92u32),
                BigUint::from(70u32),
            ]
        );

        let k = Fp::new(101).unwrap();
        let [g0, g1, g2, _] = geometry.shifted_cubic_u64().unwrap();
        let [a2, a4, a6] = geometry
            .companion_coefficients()
            .each_ref()
            .map(|value| value.to_u64().unwrap());
        for u in 1..k.p {
            let u2 = k.mul(u, u);
            let source_rhs = k.add(g0, k.mul(u2, k.add(g1, k.mul(u2, k.add(g2, u2)))));
            let z = k.mul(g0, k.inv(u2));
            let companion_rhs = k.add(a6, k.mul(z, k.add(a4, k.mul(z, k.add(a2, z)))));
            let u3 = k.mul(u2, u);
            let multiplier = k.mul(g0, k.inv(u3));
            assert_eq!(
                k.mul(k.mul(multiplier, multiplier), source_rhs),
                companion_rhs
            );
        }

        // The two split source infinities have v/u^3 = +/-1, hence map to
        // the distinct finite points (0,+/-g0) on the companion quotient.
        let infinity_y = [g0, k.neg(g0)];
        assert_ne!(infinity_y[0], infinity_y[1]);
        for y in infinity_y {
            assert_eq!(k.mul(y, y), a6);
        }
    }

    fn sample(p: u64, seed: u64) -> Vec<Bielliptic> {
        let mut out = vec![];
        let mut s = seed;
        while out.len() < 6 {
            s = s.wrapping_mul(6364136223846793005).wrapping_add(1);
            let c = [(s >> 3) % p, (s >> 13) % p, (s >> 23) % p, (s >> 33) % p];
            if let Ok(b) = Bielliptic::new(p, c) {
                out.push(b);
            }
        }
        out
    }

    #[test]
    fn push_pull_identities_on_arbitrary_divisors() {
        for p in [101u64, 211, 1009] {
            for b in sample(p, p) {
                let mut rng = StdRng::seed_from_u64(p);
                for q in [Quotient::E1, Quotient::E2] {
                    let e = *b.curve(q);
                    let mut generic = 0;
                    for s in 0..60 {
                        let pt = e.point_from_seed(s * 101 + 7);
                        if !b.fiber_generic(q, &pt) {
                            continue; // ramification locus, handled separately below
                        }
                        let d = b.pull(q, &pt);
                        assert!(b.jac.is_valid(&d));
                        assert_eq!(d.degree(), 2, "generic fiber ⇒ weight-2 class");
                        assert_eq!(b.push(q, &d), e.mul(&pt, 2), "φ_*φ^* = [2]");
                        let other = match q {
                            Quotient::E1 => Quotient::E2,
                            Quotient::E2 => Quotient::E1,
                        };
                        assert_eq!(b.push(other, &d), None, "cross composite is zero");
                        generic += 1;
                    }
                    assert!(
                        generic >= 20,
                        "enough generic fibers sampled (got {generic})"
                    );
                }
                for _ in 0..60 {
                    let d1 = b.jac.random(&mut rng);
                    let d2 = b.jac.random(&mut rng);
                    for q in [Quotient::E1, Quotient::E2] {
                        let e = b.curve(q);
                        assert_eq!(
                            b.push(q, &b.jac.add(&d1, &d2)),
                            e.add(&b.push(q, &d1), &b.push(q, &d2)),
                            "push is a homomorphism"
                        );
                    }
                    let e1_component = b.pull(Quotient::E1, &b.push(Quotient::E1, &d1));
                    let e2_component = b.pull(Quotient::E2, &b.push(Quotient::E2, &d1));
                    assert_eq!(
                        b.jac.add(&e1_component, &e2_component),
                        b.jac.mul(&d1, 2),
                        "P1*N1 + P2*N2 = [2] on an arbitrary source class"
                    );
                }
                // (2,2)-isogeny E1 × E2 → J(C) preserves the point count.
                assert_eq!(b.jac.jacobian_order().unwrap(), b.e1.order() * b.e2.order());
            }
        }
    }

    #[test]
    fn ramified_and_infinity_fibers_are_handled_explicitly() {
        // F(T)=T^3-2T+1 has the square root T=1, so the quintic conversion is
        // available; F(0)=1 also makes both quotients' finite branch points
        // rational and keeps the exceptional-support check deterministic.
        let b = Bielliptic::new(101, [1, 99, 0, 1]).unwrap();

        // In the quintic chart t=1/(x-x0), t=0 is either source infinity;
        // both map to the E1 identity.  The original u=0 fibre is t=-1 and
        // both of its points map to the E2 identity.  Check the exceptional
        // projective behavior directly instead of inferring it from a class.
        for y in [1, 100] {
            let y = F2::base(y);
            assert!(b.on_quintic(F2::ZERO, y));
            assert_eq!(b.phi(Quotient::E1, F2::ZERO, y), None);
        }
        let t_at_u_zero = F2::base(100);
        for y in [1, 100] {
            let y = F2::base(y);
            assert!(b.on_quintic(t_at_u_zero, y));
            assert_eq!(b.phi(Quotient::E2, t_at_u_zero, y), None);
        }

        for q in [Quotient::E1, Quotient::E2] {
            let other = match q {
                Quotient::E1 => Quotient::E2,
                Quotient::E2 => Quotient::E1,
            };
            let curve = b.curve(q);
            for y in [1, 100] {
                let branch = Some((F2::ZERO, F2::base(y)));
                assert!(curve.on_curve(&branch));
                assert!(!b.fiber_generic(q, &branch));
                let pulled = b.pull(q, &branch);
                assert!(b.jac.is_valid(&pulled));
                assert_eq!(pulled.degree(), 2);
                assert_eq!(b.push(q, &pulled), curve.mul(&branch, 2));
                assert_eq!(b.push(other, &pulled), None);
            }

            assert_eq!(b.pull(q, &None), Divisor::IDENTITY);
            assert_eq!(b.push(q, &Divisor::IDENTITY), None);
        }
    }

    #[test]
    fn large_prime_order_branch_point_is_exceptional_but_supported() {
        let b = Bielliptic::new(101, [1, 0, 9, 1]).unwrap();
        let point = Some((F2::ZERO, F2::ONE));
        let curve = b.curve(Quotient::E1);
        assert!(curve.on_curve(&point));
        assert_eq!(curve.mul(&point, 23), None);
        for scalar in 1..23 {
            assert_ne!(curve.mul(&point, scalar), None);
        }
        assert!(!b.fiber_generic(Quotient::E1, &point));
        let pulled = b.pull(Quotient::E1, &point);
        assert!(b.jac.is_valid(&pulled));
        assert_eq!(b.push(Quotient::E1, &pulled), curve.mul(&point, 2));
        assert_eq!(b.push(Quotient::E2, &pulled), None);
    }

    #[test]
    fn nonunit_companion_constant_replays_exact_exceptional_push_pull() {
        let k = Fp::new(101).unwrap();

        // Exact reported branch fixture: F(T)=T^3+2 gives
        // E2: w^2=z^3+4 and Q=(0,2).  This sextic has no rational
        // Weierstrass point, so replay the production exceptional-fibre
        // formulas directly rather than claiming the quintic backend applies.
        let curve = Curve::new(k, 0, 0, 4).unwrap();
        let point = Some((F2::ZERO, F2::base(2)));
        let preimages = e2_zero_branch_preimages(&k, 2, F2::base(2));
        assert_eq!(
            preimages,
            [Some((F2::ZERO, F2::ONE)), Some((F2::ZERO, F2::ONE)),]
        );
        let pushed = preimages.into_iter().fold(None, |sum, preimage| {
            let (_, source_y) = preimage.expect("the branch preimage is affine in this chart");
            curve.add(&sum, &e2_zero_branch_image(&k, 2, source_y))
        });
        assert_eq!(pushed, curve.mul(&point, 2));
        assert_eq!(pushed, Some((F2::ZERO, F2::base(99))));

        // A nearby squarefree F with the same nonunit constant and a rational
        // Weierstrass point exercises the complete legacy pull/push path.
        let backend = Bielliptic::new(101, [2, 0, 98, 1]).unwrap();
        let backend_curve = backend.curve(Quotient::E2);
        assert!(backend_curve.on_curve(&point));
        let pulled = backend.pull(Quotient::E2, &point);
        assert!(backend.jac.is_valid(&pulled));
        assert_eq!(
            backend.push(Quotient::E2, &pulled),
            backend_curve.mul(&point, 2)
        );
    }
}
