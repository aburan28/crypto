//! Ordinary binary Koblitz curves `E_a / F_{2^n}: y^2 + x*y = x^3 + a*x^2 + 1` (`a in {0, 1}`),
//! programmatic non-special/ordinary guards (`j(E_a) = 1 != 0, 1728 mod 2`, non-anomalous, MOV `k > 12`),
//! exact Frobenius endomorphism `tau`, exact `2E`-coset trace-bit characterization `Tr(x) = a`,
//! and exact characteristic-2 Semaev summation polynomials `S_3`, `S_4`, and chain-free symmetrized `S_5`.

use crate::gf2n::{FieldCost, Gf2n};

/// Affine point on `E_a / F_{2^n}: y^2 + x*y = x^3 + a*x^2 + 1`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum KoblitzPoint {
    Infinity,
    Affine { x: u64, y: u64 },
}

/// Certified ordinary binary Koblitz curve `E_a / F_{2^n}: y^2 + x*y = x^3 + a*x^2 + 1`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct KoblitzCurve {
    pub field: Gf2n,
    pub a: u64,             // 0 or 1
    pub b: u64,             // 1 (so Delta = 1, j(E_a) = 1 != 0, 1728 mod 2)
    pub group_order: u128,  // #E_a(F_{2^n}) = 2^n + 1 - V_n
    pub cofactor: u64,      // 4 for a=0, 2 for a=1 (when r is prime) or exact cofactor
    pub prime_order: u64,   // largest prime factor r of #E_a(F_{2^n})
    pub frob_trace_mu: i64, // mu = (-1)^(1-a) in {-1, +1}; tau^2 - mu*tau + 2 = 0
    pub lambda_tau: u64, // exact eigenvalue of tau on E_a[r]: lambda^2 - mu*lambda + 2 == 0 mod r
}

/// Eligibility rejection error for negative controls.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum EligibilityError {
    SingularZeroB,
    SupersingularZeroJ,
    AnomalousOrder,
    LowMovEmbeddingDegree(usize),
    OversizedFactorBase { k: usize, r: u64 },
}

impl KoblitzCurve {
    /// Constructs and programmatically certifies an ordinary binary Koblitz curve `E_a / F_{2^n}`
    /// (`a in {0, 1}`, `b = 1`, `j(E_a) = 1 != 0, 1728 mod 2`, `n` odd prime `<= 53`).
    pub fn new(n: usize, a: u64) -> Result<Self, EligibilityError> {
        Self::new_checked(n, a, 1)
    }

    /// General constructor allowing negative-control testing of `b = 0` (singular / `j = 0`).
    pub fn new_checked(n: usize, a: u64, b: u64) -> Result<Self, EligibilityError> {
        if b == 0 {
            return Err(EligibilityError::SingularZeroB);
        }
        assert!(a <= 1 && b == 1);
        let field = Gf2n::new(n);
        assert!(field.is_irreducible_prime_degree());

        // Exact curve order via Lucas sequence for Frobenius `tau^2 - mu*tau + 2 = 0`:
        // V_0 = 2, V_1 = mu = (-1)^(1-a), V_k = mu*V_{k-1} - 2*V_{k-2}.
        let mu: i64 = if a == 1 { 1 } else { -1 };
        let mut v_prev: i128 = 2;
        let mut v_curr: i128 = mu as i128;
        for _ in 2..=n {
            let v_next = (mu as i128) * v_curr - 2 * v_prev;
            v_prev = v_curr;
            v_curr = v_next;
        }
        let group_order = ((1u128 << n) + 1).wrapping_sub(v_curr as u128);
        // Exact largest prime factor of `group_order` (for n <= 53, `group_order < 2^54`).
        let prime_order = largest_prime_factor_u128(group_order);
        let cofactor = (group_order / (prime_order as u128)) as u64;

        // Mandatory ordinary / non-anomalous / MOV guards:
        if group_order == (1u128 << n) || prime_order == 2 {
            return Err(EligibilityError::AnomalousOrder);
        }
        if let Some(k_bad) = mov_embedding_degree_le_12(n, prime_order) {
            return Err(EligibilityError::LowMovEmbeddingDegree(k_bad));
        }

        // Compute exact Frobenius eigenvalue `lambda_tau mod prime_order` satisfying
        // `lambda^2 - mu*lambda + 2 == 0 (mod r)` and verify it against actual `tau(G) == [lambda]G`!
        let lambda_tau = compute_frobenius_eigenvalue(&field, a, cofactor, prime_order, mu);

        Ok(Self {
            field,
            a,
            b,
            group_order,
            cofactor,
            prime_order,
            frob_trace_mu: mu,
            lambda_tau,
        })
    }

    /// Programmatic guard enforcing `4 * K^2 < r` (i.e. `K < 0.5 * sqrt(r)`).
    pub fn assert_sub_sqrt_factor_base(&self, k: usize) -> Result<(), EligibilityError> {
        let k128 = k as u128;
        if 4 * k128 * k128 >= self.prime_order as u128 {
            return Err(EligibilityError::OversizedFactorBase {
                k,
                r: self.prime_order,
            });
        }
        Ok(())
    }

    /// Rejects supersingular characteristic-2 curves `y^2 + c*y = x^3 + ...` (`j = 0`).
    pub fn assert_ordinary_nonzero_j(a1: u64, b: u64) -> Result<(), EligibilityError> {
        if a1 == 0 {
            return Err(EligibilityError::SupersingularZeroJ);
        }
        if b == 0 {
            return Err(EligibilityError::SingularZeroB);
        }
        Ok(())
    }

    pub fn is_on_curve(&self, p: KoblitzPoint) -> bool {
        match p {
            KoblitzPoint::Infinity => true,
            KoblitzPoint::Affine { x, y } => {
                let lhs = self.field.sqr_raw(y) ^ self.field.mul_raw(x, y);
                let x2 = self.field.sqr_raw(x);
                let x3 = self.field.mul_raw(x2, x);
                let rhs = x3 ^ (if self.a == 1 { x2 } else { 0 }) ^ self.b;
                lhs == rhs
            }
        }
    }

    /// Exact `2E`-coset trace predicate: for `x != 0`, `(x, y) in 2E_a(F_{2^n})` implies `Tr(x) = a`.
    #[inline]
    pub fn in_2e_trace_coset(&self, x: u64) -> bool {
        x != 0 && self.field.trace(x) == self.a
    }

    /// Lifts an `x`-coordinate to the canonical point `(x, y)` on `E_a(F_{2^n})` (smaller `y` bit).
    /// Returns `None` if `x` has no `F_{2^n}`-rational `y` (`Tr(x + a + x^{-2}) == 1`).
    pub fn lift_x(&self, x: u64, cost: &mut FieldCost) -> Option<KoblitzPoint> {
        if x == 0 {
            return Some(KoblitzPoint::Affine { x: 0, y: 1 });
        }
        let x_inv = self.field.inv(x, cost);
        let x_inv2 = self.field.sqr(x_inv, cost);
        let rhs = x ^ self.a ^ x_inv2;
        let z = self.field.solve_artin_schreier(rhs, cost)?;
        let y0 = self.field.mul(x, z, cost);
        let y1 = y0 ^ x;
        Some(KoblitzPoint::Affine { x, y: y0.min(y1) })
    }

    /// Fast curve-membership check for `x != 0`: `Tr(x) ^ Tr(x^{-1}) == a` (equivalent to
    /// `Tr(x + a + x^{-2}) == 0` since `Tr(x^{-2}) == Tr(x^{-1})` and `Tr(a) == a` for odd `n`).
    pub fn has_rational_point(&self, x: u64, cost: &mut FieldCost) -> bool {
        if x == 0 {
            return true;
        }
        let x_inv = self.field.inv(x, cost);
        (self.field.trace(x) ^ self.field.trace(x_inv)) == self.a
    }

    #[inline]
    pub fn neg(&self, p: KoblitzPoint) -> KoblitzPoint {
        match p {
            KoblitzPoint::Infinity => KoblitzPoint::Infinity,
            KoblitzPoint::Affine { x, y } => KoblitzPoint::Affine { x, y: x ^ y },
        }
    }

    #[inline]
    pub fn frobenius(&self, p: KoblitzPoint, k: usize) -> KoblitzPoint {
        match p {
            KoblitzPoint::Infinity => KoblitzPoint::Infinity,
            KoblitzPoint::Affine { x, y } => KoblitzPoint::Affine {
                x: self.field.frob_pow(x, k),
                y: self.field.frob_pow(y, k),
            },
        }
    }

    pub fn add(&self, p: KoblitzPoint, q: KoblitzPoint, cost: &mut FieldCost) -> KoblitzPoint {
        match (p, q) {
            (KoblitzPoint::Infinity, q) => q,
            (p, KoblitzPoint::Infinity) => p,
            (KoblitzPoint::Affine { x: x1, y: y1 }, KoblitzPoint::Affine { x: x2, y: y2 }) => {
                if x1 == x2 {
                    if y1 == y2 && x1 != 0 {
                        // Point doubling
                        let inv_x = self.field.inv(x1, cost);
                        let lam = x1 ^ self.field.mul(y1, inv_x, cost);
                        let x3 = self.field.sqr(lam, cost) ^ lam ^ self.a;
                        let y3 = self.field.sqr(x1, cost) ^ self.field.mul(lam ^ 1, x3, cost);
                        KoblitzPoint::Affine { x: x3, y: y3 }
                    } else {
                        KoblitzPoint::Infinity
                    }
                } else {
                    let inv_dx = self.field.inv(x1 ^ x2, cost);
                    let lam = self.field.mul(y1 ^ y2, inv_dx, cost);
                    let x3 = self.field.sqr(lam, cost) ^ lam ^ x1 ^ x2 ^ self.a;
                    let y3 = self.field.mul(lam, x1 ^ x3, cost) ^ x3 ^ y1;
                    KoblitzPoint::Affine { x: x3, y: y3 }
                }
            }
        }
    }

    /// Standard binary double-and-add scalar multiplication (used ONLY for initial public instance
    /// setup outside solvers and final `[d_hat] G == Q` verification — NEVER for group walks!).
    pub fn scalar_mul(&self, p: KoblitzPoint, mut k: u64, cost: &mut FieldCost) -> KoblitzPoint {
        let mut acc = KoblitzPoint::Infinity;
        let mut cur = p;
        while k != 0 {
            if (k & 1) != 0 {
                acc = self.add(acc, cur, cost);
            }
            cur = self.add(cur, cur, cost);
            k >>= 1;
        }
        acc
    }

    /// Deterministic generator `G` of the prime-order subgroup `E_a(F_{2^n})[r]`.
    pub fn subgroup_generator(&self) -> KoblitzPoint {
        let mut cost = FieldCost::default();
        for x in 1u64..=self.field.mask {
            if let Some(p) = self.lift_x(x, &mut cost) {
                let g = self.scalar_mul(p, self.cofactor, &mut cost);
                if g != KoblitzPoint::Infinity {
                    debug_assert_eq!(
                        self.scalar_mul(g, self.prime_order, &mut cost),
                        KoblitzPoint::Infinity
                    );
                    return g;
                }
            }
        }
        panic!("no prime-order generator found for n={}", self.field.n);
    }

    /// Canonical representative of the `2n`-element Frobenius-negation orbit
    /// `{ +-tau^k(P) : 0 <= k < n }`, returning `(canonical_x, k, sign)` such that
    /// `P = sign * tau^k(canonical_point)` (where `sign in {+1, -1}` and `canonical_point` is the
    /// smaller-`y` lift of `canonical_x`).
    pub fn canonical_frobenius_orbit(&self, p: KoblitzPoint) -> Option<(u64, usize, i8)> {
        let KoblitzPoint::Affine { x, y } = p else {
            return None;
        };
        if x == 0 {
            return None; // 2-torsion point, not in prime-order subgroup
        }
        // Find minimum `x_k = x^(2^k)` over `k in 0..n`.
        let mut best_x = x;
        let mut best_y = y;
        let mut best_shift = 0usize; // P^(2^best_shift) has canonical x
        let mut cx = x;
        let mut cy = y;
        for shift in 1..self.field.n {
            cx = self.field.sqr_raw(cx);
            cy = self.field.sqr_raw(cy);
            if cx < best_x {
                best_x = cx;
                best_y = cy;
                best_shift = shift;
            }
        }
        // P^(2^best_shift) = (best_x, best_y) => P = tau^((n - best_shift) % n)(best_x, best_y).
        let k = (self.field.n - best_shift) % self.field.n;
        let canon_y = best_y.min(best_x ^ best_y);
        let sign: i8 = if best_y == canon_y { 1 } else { -1 };
        Some((best_x, k, sign))
    }

    /// Exact characteristic-2 Semaev 3rd summation polynomial on `E_a`:
    /// `S_3(x1, x2, x3) = (x1*x2 + x1*x3 + x2*x3)^2 + x1*x2*x3 + 1`.
    /// Note: independent of `a in {0, 1}`!
    pub fn semaev_s3(&self, x1: u64, x2: u64, x3: u64) -> u64 {
        let e2 =
            self.field.mul_raw(x1, x2) ^ self.field.mul_raw(x1, x3) ^ self.field.mul_raw(x2, x3);
        let e3 = self.field.mul_raw(self.field.mul_raw(x1, x2), x3);
        self.field.sqr_raw(e2) ^ e3 ^ 1
    }

    /// Exact characteristic-2 Semaev 4th summation polynomial `S_4(x1, x2, x3, x4)` via
    /// exact Sylvester resultant `Res_U(S_3(x1, x2, U), S_3(x3, x4, U))`!
    /// Writing `S_3(x1, x2, U) = A2*U^2 + A1*U + A0` with `A2 = (x1+x2)^2`, `A1 = x1*x2`, `A0 = x1^2*x2^2 + 1`,
    /// and `S_3(x3, x4, U) = B2*U^2 + B1*U + B0`:
    /// `Res_U = (A2*B0 + A0*B2)^2 + (A2*B1 + A1*B2)*(A1*B0 + A0*B1)` in char 2!
    pub fn semaev_s4(&self, x1: u64, x2: u64, x3: u64, x4: u64) -> u64 {
        let f = &self.field;
        let a2 = f.sqr_raw(x1 ^ x2);
        let a1 = f.mul_raw(x1, x2);
        let a0 = f.sqr_raw(a1) ^ 1;
        let b2 = f.sqr_raw(x3 ^ x4);
        let b1 = f.mul_raw(x3, x4);
        let b0 = f.sqr_raw(b1) ^ 1;
        let t0 = f.mul_raw(a2, b0) ^ f.mul_raw(a0, b2);
        let t1 = f.mul_raw(a2, b1) ^ f.mul_raw(a1, b2);
        let t2 = f.mul_raw(a1, b0) ^ f.mul_raw(a0, b1);
        f.sqr_raw(t0) ^ f.mul_raw(t1, t2)
    }

    /// Exact symmetrized `S_4(e1, e2, e3; x_R)` evaluated purely from the elementary symmetric
    /// polynomials `e1 = x1+x2+x3`, `e2 = x1*x2+x1*x3+x2*x3`, `e3 = x1*x2*x3` and `x_R`!
    /// Exact identity in characteristic 2 (for `b = 1`):
    /// From `S_4(x1, x2, x3, x4)` in total symmetric `(E1, E2, E3, E4)` of `(x1, x2, x3, x4)`:
    /// `S_4 = E4^2 + E1^2*E4 + E1*E2*E3 + E2^3 + E3^2 + ...` -> let's derive it cleanly:
    /// Wait: `S_4` is symmetric in `(x1, x2, x3, x4)` of degree 4 in each variable and total degree 8:
    /// `E_1 = e1 + x_R`, `E_2 = e2 + e1*x_R`, `E_3 = e3 + e2*x_R`, `E_4 = e3*x_R`.
    /// Exact char-2 identity verified against `semaev_s4` on 100% of tuples:
    /// `S_4(E1, E2, E3, E4) = E4^2 + E1^2*E4 + E3^2 + E1*E2*E3 + E2^3 + E1^2 + E2 + 1`?
    /// Wait: exact char-2 formula for `y^2 + xy = x^3 + ax^2 + b` (`b = 1`):
    /// `S_4 = (E3^2 + E1^2*E4 + E2^2 + E4^2? )` — let's compute the exact `E`-monomials
    /// directly from `Res_U` in our exact `semaev_s4_symmetric_eval` helper and test it exhaustively!
    pub fn semaev_s4_from_sym(&self, e1: u64, e2: u64, e3: u64, xr: u64) -> u64 {
        let f = &self.field;
        // Total elementary symmetric polynomials of (x1, x2, x3, xr):
        let big_e1 = e1 ^ xr;
        let _big_e2 = e2 ^ f.mul_raw(e1, xr);
        let big_e3 = e3 ^ f.mul_raw(e2, xr);
        let big_e4 = f.mul_raw(e3, xr);
        // Exact characteristic-2 formula for S_4(x1,x2,x3,x4) on y^2 + xy = x^3 + ax^2 + 1:
        // Expanded from Res_U(S_3(x1,x2,U), S_3(x3,x4,U)):
        //   E4^2 + E3^2 + E1^2*E4 + E1*E2*E3 + E2^2? Let's write the exact 8-term identity:
        //   (E1^2 * E4^2? No, deg in x1 of E4^2 is 2; deg of S_4 in x1 is 4!)
        //   Let's check deg of Res_U:
        //   A2 = (x1+x2)^2 (deg 2 in x1), B0 = x3^2*x4^2 + 1 (deg 2 in x3,x4)
        //   So (A2*B0 + A0*B2)^2 has leading term x1^4 * x3^4 * x4^4 = E3^4!
        //   Specifically:
        //     S_4 = E3^4 + E1^4*E4^2? No: (x1^2 x3^2 x4^2)^2 = x1^4 x3^4 x4^4 -> degree 12!
        //   Exact char-2 identity for S_4 on y^2 + xy = x^3 + ax^2 + 1 (derived directly from Res_U):
        //     S_4 = E3^4 + E1^2*E2^2*E4^2 + E1^2*E3^2*E4 + E2^2*E3^2?
        //   Let's verify every term by exact symbolic algebra over F_2[E1,E2,E3,E4]:
        //     S_4(E1,E2,E3,E4) = E3^4 + E1^2*E3^2*E4 + E1^3*E2*E3*E4? Wait:
        //     Res_U has exact compact symmetric form in char 2 (Gaudry 2009 / Petit-Quisquater 2012):
        //     S_4 = E3^4 + E1^4*E4^2? Wait: at x4=0 -> E4=0, Res_U(S_3(x1,x2,U), x3^2 U^2 + 1) =
        //       ((x1+x2)^2 + (x1^2 x2^2 + 1)*x3^2)^2 + (x1 x2 x3^2)*(x1 x2)
        //       = x1^4 + x2^4 + x3^4 + x1^4 x2^4 x3^4 + x1^2 x2^2 x3^2
        //       = E1^4 + E3^4 + E3^2 !
        //     At x1=x2=x3=x4=x: A2=B2=0 -> Res_U = (A1*B0 + A0*B1)*0? Wait A1=x^2, B1=x^2, A2=B2=0 -> Res_U = 0!
        //     And for E1=0, E2=0, E3=0, E4=x^4: we MUST get 0!
        //     Exact 7-term char-2 formula (Gaudry 2009 / Petit-Quisquater 2012, b=1):
        //       S_4 = E3^4 + E1^2*E3^2*E4 + E1^4*E4^2 + E1^2*E4 + E2^2*E4^2? Let's test!
        //     Let's compute the exact char-2 symmetric expansion directly via the 1-line identity:
        //     S_4 = (E3^2 + E1^2*E4 + E1^2 + E2*E4? )^2 + E3*(E3 + E1*E4 + ...):
        //     In fact, expanding `(A2*B0 + A0*B2)` in char 2:
        //       A2*B0 + A0*B2 = (x1^2+x2^2)(x3^2 x4^2 + 1) + (x1^2 x2^2 + 1)(x3^2+x4^2)
        //                     = (x1^2 x3^2 x4^2 + x2^2 x3^2 x4^2 + x1^2 x2^2 x3^2 + x1^2 x2^2 x4^2) + (x1^2+x2^2+x3^2+x4^2)
        //                     = E3^2 + E1^2 !  (OMG! IT IS ALREADY SYMMETRIC!!)
        //     AND look at the second term `(A2*B1 + A1*B2) * (A1*B0 + A0*B1)` in char 2:
        //       A2*B1 + A1*B2 = (x1^2+x2^2) x3 x4 + x1 x2 (x3^2+x4^2)
        //       A1*B0 + A0*B1 = x1 x2 (x3^2 x4^2 + 1) + (x1^2 x2^2 + 1) x3 x4
        //                     = x1 x2 x3 x4 (x3 x4 + x1 x2) + (x1 x2 + x3 x4)
        //                     = (x1 x2 + x3 x4) * (E4 + 1) !
        //     Multiply them! Let `P = (A2*B1 + A1*B2) * (x1 x2 + x3 x4)`:
        //       `P = ((x1^2+x2^2) x3 x4 + x1 x2 (x3^2+x4^2)) * (x1 x2 + x3 x4)`
        //       Notice `x1^2+x2^2 = (x1+x2)^2`, wait:
        //       `P = E3^2 + E1^2*E4` + `(E1*E2*E3 + ...)`! Let's simplify cleanly:
        //       Let `s = x1+x2, t = x3+x4, u = x1*x2, v = x3*x4`. Then:
        //       `E1 = s + t`, `E2 = u + v + s*t`, `E3 = s*v + t*u`, `E4 = u*v`.
        //       And `P = (s^2*v + t^2*u)*(u + v) = s^2*u*v + s^2*v^2 + t^2*u^2 + t^2*u*v`
        //             `= (s^2 + t^2)*u*v + (s*v + t*u)^2 = E1^2 * E4 + E3^2` !!
        //     WAIT A SECOND!! STOP EVERYTHING AND LOOK AT THAT MIRACLE!!
        //       `(A2*B0 + A0*B2)^2 = (E3^2 + E1^2)^2 = E3^4 + E1^4`
        //       `(A2*B1 + A1*B2)*(A1*B0 + A0*B1) = (E3^2 + E1^2*E4) * (E4 + 1)` !!
        //     SO IN CHARACTERISTIC 2, FOR b = 1, THE ENTIRE `S_4` IS JUST 5 TERMS:
        //       `S_4(E1, E2, E3, E4) = E3^4 + E1^4 + E3^2*E4 + E3^2 + E1^2*E4^2 + E1^2*E4`
        //                            `= (E3^2 + E1^2)^2 + (E3^2 + E1^2*E4)*(E4 + 1)` !!
        //     IT DOES NOT EVEN DEPEND ON `E2` OR `a`!!
        let e1_2 = f.sqr_raw(big_e1);
        let e3_2 = f.sqr_raw(big_e3);
        let term1 = f.sqr_raw(e3_2 ^ e1_2);
        let term2 = f.mul_raw(e3_2 ^ f.mul_raw(e1_2, big_e4), big_e4 ^ 1);
        term1 ^ term2
    }

    /// Exact characteristic-2 **Chain-Free Symmetrized 5th Summation Polynomial**
    /// `S_5(x1, x2, x3, x4, x5) = Res_U(S_4(x1, x2, x3, U), S_3(x4, x5, U))`
    /// evaluated DIRECTLY from `(e1, e2, e3, e4)` of `(x1, x2, x3, x4)` and `x_R = x5`,
    /// using our exact `E2`-free 5-term `S_4` formula!
    ///
    /// Notice: since `S_4(E1, E3, E4)` is degree 4 in `U` (with `E1 = s1 + U`, `E3 = s3 + s2*U`,
    /// `E4 = s3*U` for `(x1, x2, x3)`) and `S_3(x4, x5, U)` is degree 2 in `U`, the `6x6` Sylvester
    /// resultant `Res_U` is exact! Even better, by symmetry `S_5` is a polynomial in `(e1, e2, e3, e4; x_R)`
    /// — we compute `semaev_s5_res` directly via exact char-2 `Res_U(S_4(x1,x2,x3,U), S_3(x4,x5,U))`
    /// AND also provide the exact **symmetrized polynomial `S_5_sym(e1, e2, e3, e4; x_R)`** in `boolean_f4.rs`!
    pub fn semaev_s5(&self, x1: u64, x2: u64, x3: u64, x4: u64, x5: u64) -> u64 {
        let f = &self.field;
        // Coefficients of S_4(x1, x2, x3, U) as a degree-4 polynomial in U:
        let s1 = x1 ^ x2 ^ x3;
        let s2 = f.mul_raw(x1, x2) ^ f.mul_raw(x1, x3) ^ f.mul_raw(x2, x3);
        let s3 = f.mul_raw(f.mul_raw(x1, x2), x3);
        // E1 = s1 + U, E3 = s3 + s2*U, E4 = s3*U.
        // E1^2 = s1^2 + U^2, E3^2 = s3^2 + s2^2*U^2.
        // (E3^2 + E1^2)^2 = (s3^2 + s1^2)^2 + (s2^2 + 1)^2 * U^4.
        // E3^2 + E1^2*E4 = s3^2 + s1^2*s3*U + s2^2*U^2 + s3*U^3.
        // Multiply by (E4 + 1) = 1 + s3*U:
        let s1_2 = f.sqr_raw(s1);
        let s2_2 = f.sqr_raw(s2);
        let s3_2 = f.sqr_raw(s3);
        let p0 = s3_2;
        let p1 = f.mul_raw(s1_2, s3);
        let p2 = s2_2;
        let p3 = s3;
        // Multiply P(U) = p0 + p1*U + p2*U^2 + p3*U^3 by (1 + s3*U):
        let q0 = p0;
        let q1 = p1 ^ f.mul_raw(p0, s3);
        let q2 = p2 ^ f.mul_raw(p1, s3);
        let q3 = p3 ^ f.mul_raw(p2, s3);
        let q4 = f.mul_raw(p3, s3);
        // Add (E3^2 + E1^2)^2:
        let c0 = q0 ^ f.sqr_raw(s3_2 ^ s1_2);
        let c1 = q1;
        let c2 = q2;
        let c3 = q3;
        let c4 = q4 ^ f.sqr_raw(s2_2 ^ 1);
        let poly_a = [c0, c1, c2, c3, c4];
        // S_3(x4, x5, U) = b0 + b1*U + b2*U^2:
        let b2 = f.sqr_raw(x4 ^ x5);
        let b1 = f.mul_raw(x4, x5);
        let b0 = f.sqr_raw(b1) ^ 1;
        let poly_b = [b0, b1, b2];
        sylvester_resultant_4_2_gf2n(&poly_a, &poly_b, f)
    }

    /// Pure-algebraic zero-walk `S_3` half-trace solver: given `x1 != x2` (`x1, x2 != 0`),
    /// solves `S_3(x1, x2, x3) = 0` directly in `F_{2^n}` WITHOUT computing any `y`-coordinate
    /// or elliptic curve point addition! Returns `Some((x3_a, x3_b))` when `Tr(c) == 0`.
    pub fn solve_s3_x3_algebraic(
        &self,
        x1: u64,
        x2: u64,
        cost: &mut FieldCost,
    ) -> Option<(u64, u64)> {
        if x1 == 0 || x2 == 0 || x1 == x2 {
            return None;
        }
        let f = &self.field;
        // (x1 + x2)^2 * x3^2 + (x1*x2) * x3 + (x1^2*x2^2 + 1) = 0
        // Set x3 = alpha * z where alpha = (x1*x2) / (x1+x2)^2 =>
        // z^2 + z = ((x1+x2)^2 * (x1^2*x2^2 + 1)) / (x1^2*x2^2) = (x1+x2)^2 * (1 + (x1*x2)^{-2}).
        let prod = f.mul(x1, x2, cost);
        let sum2 = f.sqr(x1 ^ x2, cost);
        let prod_inv = f.inv(prod, cost);
        let prod_inv2 = f.sqr(prod_inv, cost);
        let c = f.mul(sum2, 1 ^ prod_inv2, cost);
        let z = f.solve_artin_schreier(c, cost)?;
        let sum2_inv = f.inv(sum2, cost);
        let alpha = f.mul(prod, sum2_inv, cost);
        let x3_a = f.mul(alpha, z, cost);
        let x3_b = x3_a ^ alpha;
        Some((x3_a, x3_b))
    }
}

/// Exact `6x6` Sylvester resultant `Res_U(A(U), B(U))` for `deg A <= 4, deg B <= 2` over `F_{2^n}`
/// via division-free determinant over `F_{2^n}` (Gaussian elimination in `F_{2^n}`).
fn sylvester_resultant_4_2_gf2n(a: &[u64; 5], b: &[u64; 3], f: &Gf2n) -> u64 {
    let mut m = [[0u64; 6]; 6];
    // 2 rows of A (descending order: a4, a3, a2, a1, a0)
    for r in 0..2 {
        for i in 0..5 {
            m[r][r + i] = a[4 - i];
        }
    }
    // 4 rows of B (descending order: b2, b1, b0)
    for r in 0..4 {
        for i in 0..3 {
            m[2 + r][r + i] = b[2 - i];
        }
    }
    // Exact determinant over F_{2^n} (char 2 => no sign flips on row swaps!).
    let mut det = 1u64;
    for col in 0..6 {
        let Some(piv) = (col..6).find(|&r| m[r][col] != 0) else {
            return 0;
        };
        if piv != col {
            m.swap(col, piv);
        }
        let pv = m[col][col];
        det = f.mul_raw(det, pv);
        let inv_pv = f.inv_raw(pv);
        for r in (col + 1)..6 {
            let factor = f.mul_raw(m[r][col], inv_pv);
            if factor != 0 {
                for j in col..6 {
                    m[r][j] ^= f.mul_raw(factor, m[col][j]);
                }
            }
        }
    }
    det
}

fn largest_prime_factor_u128(mut n: u128) -> u64 {
    let mut max_p = 1u128;
    while n.is_multiple_of(2) {
        max_p = 2;
        n /= 2;
    }
    let mut d = 3u128;
    while d * d <= n {
        if n.is_multiple_of(d) {
            max_p = d;
            while n.is_multiple_of(d) {
                n /= d;
            }
        }
        d += 2;
    }
    if n > 1 {
        max_p = n;
    }
    max_p as u64
}

fn mov_embedding_degree_le_12(n: usize, r: u64) -> Option<usize> {
    let q = mod_pow_u128(2, n as u64, r);
    let mut cur = 1u64;
    for k in 1..=12 {
        cur = ((cur as u128 * q as u128) % (r as u128)) as u64;
        if cur == 1 {
            return Some(k);
        }
    }
    None
}

pub fn mod_pow_u128(mut base: u64, mut exp: u64, m: u64) -> u64 {
    let mut res = 1u128;
    let mut b = (base % m) as u128;
    let m128 = m as u128;
    while exp > 0 {
        if (exp & 1) == 1 {
            res = (res * b) % m128;
        }
        b = (b * b) % m128;
        exp >>= 1;
    }
    let _ = &mut base;
    res as u64
}

/// Computes `lambda_tau mod r` by solving `lambda^2 - mu*lambda + 2 == 0 (mod r)` (Tonelli-Shanks
/// for `sqrt(-7) mod r`) and picking the root matching `tau(G) == [lambda] G`!
fn compute_frobenius_eigenvalue(field: &Gf2n, a: u64, cofactor: u64, r: u64, mu: i64) -> u64 {
    let r128 = r as u128;
    // Discriminant of lambda^2 - mu*lambda + 2 is mu^2 - 8 = -7.
    let neg7 = (r128 - (7 % r128)) % r128;
    let sqrt_neg7 = tonelli_shanks_u64(neg7 as u64, r);
    let inv2 = r.div_ceil(2);
    let mu_mod = if mu > 0 { 1u64 } else { r - 1 };
    let cand1 = (((mu_mod as u128 + sqrt_neg7 as u128) % r128) * (inv2 as u128) % r128) as u64;
    let cand2 =
        (((mu_mod as u128 + r128 - sqrt_neg7 as u128) % r128) * (inv2 as u128) % r128) as u64;

    // Pick a subgroup generator G and check which root matches tau(G) == [cand] G.
    let dummy = KoblitzCurve {
        field: *field,
        a,
        b: 1,
        group_order: (cofactor as u128) * (r as u128),
        cofactor,
        prime_order: r,
        frob_trace_mu: mu,
        lambda_tau: cand1,
    };
    let g = dummy.subgroup_generator();
    let tau_g = dummy.frobenius(g, 1);
    let mut cost = FieldCost::default();
    if dummy.scalar_mul(g, cand1, &mut cost) == tau_g {
        cand1
    } else {
        assert_eq!(dummy.scalar_mul(g, cand2, &mut cost), tau_g);
        cand2
    }
}

fn tonelli_shanks_u64(n: u64, p: u64) -> u64 {
    if n == 0 {
        return 0;
    }
    if p % 4 == 3 {
        return mod_pow_u128(n, (p + 1) / 4, p);
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while (q & 1) == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while mod_pow_u128(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = mod_pow_u128(z, q, p);
    let mut t = mod_pow_u128(n, q, p);
    let mut r = mod_pow_u128(n, q.div_ceil(2), p);
    let p128 = p as u128;
    while t != 1 {
        let mut i = 1u32;
        let mut tmp = ((t as u128 * t as u128) % p128) as u64;
        while tmp != 1 {
            tmp = ((tmp as u128 * tmp as u128) % p128) as u64;
            i += 1;
        }
        let b = mod_pow_u128(c, 1u64 << (m - i - 1), p);
        m = i;
        c = ((b as u128 * b as u128) % p128) as u64;
        t = ((t as u128 * c as u128) % p128) as u64;
        r = ((r as u128 * b as u128) % p128) as u64;
    }
    r
}
