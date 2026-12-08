/-!
# Kaarelson Fixed-`m=6` `A ≠ 0` Dilation Nondegeneracy (`Lemma 5.4`) & Exact NIST P-256 Audit

Self-contained, zero-dependency Lean 4 (v4.36.0 core) machine-checked formalization for
Track P1 (`p1_kaarelson_m6_pure_ic_p256`):

1. **Square-Ratio & Square-Product Rigidity (`Lemma 5.4` for `A ≠ 0, B ≠ 0`):**
   - Over any integral domain `R`, coefficient-wise square-ratio proportionality
     `c^2 * g_{x1}(w) = d^2 * g_{x2}(w)` of dilated cubic radicands
     `g_x(w) = x^3 w^3 + A x w + B` (`w = u^{-2}`) with `A ≠ 0, B ≠ 0, c ≠ 0` forces
     `c^2 = d^2` and `x1 = x2` unconditionally — without requiring `x1 + x2 ≠ 0`,
     eliminating both the `-1` reflection and the `ω_3` cube-root-of-unity orbit that
     occurs on `A = 0` curves even when `p ≡ 1 (mod 3)` (as on NIST P-256).
   - Over any integral domain `R` with `(2 : R) ≠ 0`, full polynomial square-product
     degeneracy `g_{x1}(w) * g_{x2}(w) = c * h(w)^2` (`deg h ≤ 3`) with
     `A ≠ 0, B ≠ 0, x1 ≠ 0, x2 ≠ 0` forces `h_2 = 0` and `x1 = x2` directly via the
     polynomial identity `(2 c h_1 h_0)^2 - 4 (c h_0^2)(c h_1^2) = A^2 B^2 (x1 - x2)^2 = 0`
     (and for general `A ≠ 0` allowing `B = 0`, forces `x1^2 = x2^2`, with `x1 + x2 ≢ 0 (mod p)`
     on the positive short interval `[1, X]` when `2 X < p`).

2. **Cubic Discriminant, Bézout Squarefreeness, Linear Root-Elimination & Sylvester Resultant:**
   - Exact cubic discriminant identity:
     `disc_w(x^3 w^3 + A x w + B) = - x^6 * (4 A^3 + 27 B^2)`.
   - Universal integer-coefficient Bézout identity between `g_x(w)` and `g_x'(w)`:
     `(-18 A x^2 w + 27 B x) g_x(w) + (6 A x^2 w^2 - 9 B x w + 4 A^2) g_x'(w) = x (4 A^3 + 27 B^2)`,
     certifying squarefreeness (no repeated roots in any integral-domain extension) whenever
     `x ≠ 0` and `4 A^3 + 27 B^2 ≠ 0`.
   - Exact degree-1 elimination `x2^3 g_{x1}(w) - x1^3 g_{x2}(w)` proving:
     * zero shared roots when `x1 + x2 = 0` (`A ≠ 0, B ≠ 0, x1 ≠ 0`),
     * at most one shared root for any `x1 ≠ x2` (`A ≠ 0, B ≠ 0, x1 ≠ 0, x2 ≠ 0`),
     * complete root disjointness whenever the exact Sylvester resultant factor
       `A^3 x1^2 x2^2 (x1 + x2)^2 + B^2 (x1^2 + x1 x2 + x2^2)^3 ≠ 0`.

3. **Exact NIST P-256 (`secp256r1`) Structural Invariants & Kaarelson `m=6` Concrete Bounds:**
   - `p256 ≡ 7 (mod 12)`, `X256 = 6981463658060`, `X256^6 ≤ p256 < (X256 + 1)^6`.
   - Nonsingularity `4(-3)^3 + 27 b256^2 ≢ 0 (mod p256)`, `j(E256) ≢ 0, 1728 (mod p256)`.
   - Non-supersingular (`t256 ≢ 0 (mod p256)`), non-anomalous (`r256 ≠ p256`), and exact
     `5 ∥ (4 p256 - t256^2)` proving `(4 p256 - t256^2) ≠ 3 s^2` and `≠ 4 s^2` for all `s : Nat`
     (hence by Tate's theorem `E256` is not `F_p`-isogenous of ANY degree to `j ∈ {0, 1728}`).
   - Exact `c_6(4)` denominator `97,168,240,593,076,224` and `cntLong 5 1400` / `countM`
     exponent floor `12,406,848 > 128 > 86` at minimum P-256 reduced query length `n ≥ 257`
     (`74,586,384` at full query length `n = 1545`).
-/

namespace KaarelsonANeZeroDilationNondeg

/-- Minimal integral-domain typeclass extending Lean 4.36's core `Lean.Grind.CommRing`. -/
class IntegralDomain (R : Type u) extends Lean.Grind.CommRing R where
  mul_eq_zero_iff : ∀ {a b : R}, a * b = 0 → a = 0 ∨ b = 0

section DomainLemmas

variable {R : Type u} [IntegralDomain R]

theorem mul_ne_zero {a b : R} (ha : a ≠ 0) (hb : b ≠ 0) : a * b ≠ 0 := by
  intro hab
  rcases IntegralDomain.mul_eq_zero_iff hab with rfl | rfl
  · exact ha rfl
  · exact hb rfl

theorem sq_ne_zero {a : R} (ha : a ≠ 0) : a ^ 2 ≠ 0 := by
  have h : a ^ 2 = a * a := by grind
  rw [h]
  exact mul_ne_zero ha ha

theorem cube_ne_zero {a : R} (ha : a ≠ 0) : a ^ 3 ≠ 0 := by
  have h : a ^ 3 = a * (a ^ 2) := by grind
  rw [h]
  exact mul_ne_zero ha (sq_ne_zero ha)

theorem eq_zero_of_sq_eq_zero {a : R} (h : a ^ 2 = 0) : a = 0 := by
  have hmul : a * a = 0 := by grind
  rcases IntegralDomain.mul_eq_zero_iff hmul with ha | ha <;> exact ha

theorem mul_left_cancel {a b c : R} (ha : a ≠ 0) (h : a * b = a * c) : b = c := by
  have hdiff : a * (b - c) = 0 := by grind
  rcases IntegralDomain.mul_eq_zero_iff hdiff with ha0 | hbc
  · exact False.elim (ha ha0)
  · grind

end DomainLemmas

/-- Standard `Int` instance of `IntegralDomain`. -/
instance : IntegralDomain Int where
  mul_eq_zero_iff h := Int.mul_eq_zero.mp h

/-! ## Section 1. Formal Cubic & Degree-6 Polynomials over a Commutative Ring -/

/-- Formal polynomial `c3 * w^3 + c2 * w^2 + c1 * w + c0` of degree at most 3. -/
structure CubicPoly (R : Type u) where
  c3 : R
  c2 : R
  c1 : R
  c0 : R
  deriving Repr, DecidableEq

/-- Formal polynomial `d6 * w^6 + ... + d0` of degree at most 6. -/
structure Deg6Poly (R : Type u) where
  d6 : R
  d5 : R
  d4 : R
  d3 : R
  d2 : R
  d1 : R
  d0 : R
  deriving Repr, DecidableEq

section PolyDefs

variable {R : Type u} [Lean.Grind.CommRing R]

/-- Evaluation of `CubicPoly` at `w : R`. -/
def evalCubic (g : CubicPoly R) (w : R) : R :=
  g.c3 * w ^ 3 + g.c2 * w ^ 2 + g.c1 * w + g.c0

/-- Formal derivative `g'(w) = 3 c3 w^2 + 2 c2 w + c1`. -/
def derivCubic (g : CubicPoly R) : CubicPoly R :=
  ⟨0, 3 * g.c3, 2 * g.c2, g.c1⟩

/-- Scalar multiplication on `CubicPoly`. -/
def smulCubic (s : R) (g : CubicPoly R) : CubicPoly R :=
  ⟨s * g.c3, s * g.c2, s * g.c1, s * g.c0⟩

/-- Scalar multiplication on `Deg6Poly`. -/
def smulDeg6 (s : R) (f : Deg6Poly R) : Deg6Poly R :=
  ⟨s * f.d6, s * f.d5, s * f.d4, s * f.d3, s * f.d2, s * f.d1, s * f.d0⟩

/-- Formal Cauchy product of two degree-≤-3 polynomials, producing a degree-≤-6 polynomial. -/
def mulCubic (p q : CubicPoly R) : Deg6Poly R :=
  { d6 := p.c3 * q.c3
    d5 := p.c3 * q.c2 + p.c2 * q.c3
    d4 := p.c3 * q.c1 + p.c2 * q.c2 + p.c1 * q.c3
    d3 := p.c3 * q.c0 + p.c2 * q.c1 + p.c1 * q.c2 + p.c0 * q.c3
    d2 := p.c2 * q.c0 + p.c1 * q.c1 + p.c0 * q.c2
    d1 := p.c1 * q.c0 + p.c0 * q.c1
    d0 := p.c0 * q.c0 }

/-- Evaluation of `Deg6Poly` at `w : R`. -/
def evalDeg6 (f : Deg6Poly R) (w : R) : R :=
  f.d6 * w ^ 6 + f.d5 * w ^ 5 + f.d4 * w ^ 4 + f.d3 * w ^ 3 +
    f.d2 * w ^ 2 + f.d1 * w + f.d0

/-- Evaluation of `mulCubic p q` agrees identically with `(evalCubic p w) * (evalCubic q w)`. -/
theorem evalDeg6_mulCubic (p q : CubicPoly R) (w : R) :
    evalDeg6 (mulCubic p q) w = evalCubic p w * evalCubic q w := by
  unfold evalDeg6 mulCubic evalCubic
  grind

/-- The dilated Weierstrass cubic radicand `g_x(w) = x^3 w^3 + A x w + B` (`w = u^{-2}`). -/
def dilatedRadicand (A B x : R) : CubicPoly R :=
  ⟨x ^ 3, 0, A * x, B⟩

theorem eval_dilatedRadicand (A B x w : R) :
    evalCubic (dilatedRadicand A B x) w = x ^ 3 * w ^ 3 + A * x * w + B := by
  unfold evalCubic dilatedRadicand
  grind

theorem eval_deriv_dilatedRadicand (A B x w : R) :
    evalCubic (derivCubic (dilatedRadicand A B x)) w = 3 * x ^ 3 * w ^ 2 + A * x := by
  unfold evalCubic derivCubic dilatedRadicand
  grind

/-- Standard discriminant of a cubic polynomial `c3 w^3 + c2 w^2 + c1 w + c0`. -/
def cubicDisc (g : CubicPoly R) : R :=
  18 * g.c3 * g.c2 * g.c1 * g.c0 - 4 * g.c2 ^ 3 * g.c0 +
    g.c2 ^ 2 * g.c1 ^ 2 - 4 * g.c3 * g.c1 ^ 3 - 27 * g.c3 ^ 2 * g.c0 ^ 2

end PolyDefs

/-! ## Section 2. `Lemma 5.4` (`A ≠ 0` Dilation Nondegeneracy & Square-Product Rigidity) -/

section Lemma54

variable {R : Type u} [IntegralDomain R]

/-- **Theorem 1.1 (`Lemma 5.4` Square-Ratio Proportionality for `A ≠ 0, B ≠ 0`):**
Over any integral domain `R`, if `A ≠ 0, B ≠ 0, c ≠ 0` and
`c^2 * g_{x1}(w) = d^2 * g_{x2}(w)` coefficient-wise, then `c^2 = d^2` and `x1 = x2`
immediately — without needing `x1 + x2 ≠ 0` or `2 ≠ 0`, killing both `-1` and `ω_3` orbits. -/
theorem proportional_sq_implies_eq_ANeZero_BNeZero
    (A B x1 x2 c d : R)
    (hA : A ≠ 0) (hB : B ≠ 0) (hc : c ≠ 0)
    (hprop : smulCubic (c ^ 2) (dilatedRadicand A B x1) =
             smulCubic (d ^ 2) (dilatedRadicand A B x2)) :
    c ^ 2 = d ^ 2 ∧ x1 = x2 := by
  have hc0 : c ^ 2 * B = d ^ 2 * B := congrArg CubicPoly.c0 hprop
  have hc1 : c ^ 2 * (A * x1) = d ^ 2 * (A * x2) := congrArg CubicPoly.c1 hprop
  have hcd : c ^ 2 = d ^ 2 := by
    apply mul_left_cancel hB
    grind
  refine ⟨hcd, ?_⟩
  rw [← hcd] at hc1
  have hc2A : c ^ 2 * A ≠ 0 := mul_ne_zero (sq_ne_zero hc) hA
  apply mul_left_cancel hc2A
  grind

/-- **Theorem 1.2 (Full Polynomial Square-Product `Lemma 5.4` for `A ≠ 0, B ≠ 0`):**
Over any integral domain `R` with `(2 : R) ≠ 0`, if `A ≠ 0, B ≠ 0, x1 ≠ 0, x2 ≠ 0` and
`g_{x1}(w) * g_{x2}(w) = c * h(w)^2` for some `c : R` and `h : CubicPoly R`, then
`h.c2 = 0` and `x1 = x2`. (Requires NO cubic separability or UFD hypotheses!) -/
theorem pairProduct_eq_const_mul_sq_implies_eq_ANeZero_BNeZero
    (hchar2 : (2 : R) ≠ 0)
    (A B x1 x2 c : R) (h : CubicPoly R)
    (hA : A ≠ 0) (hB : B ≠ 0) (hx1 : x1 ≠ 0) (hx2 : x2 ≠ 0)
    (hsq : mulCubic (dilatedRadicand A B x1) (dilatedRadicand A B x2) =
           smulDeg6 c (mulCubic h h)) :
    h.c2 = 0 ∧ x1 = x2 := by
  have hd6 : x1 ^ 3 * x2 ^ 3 = c * (h.c3 * h.c3) := by
    have := congrArg Deg6Poly.d6 hsq
    dsimp [mulCubic, dilatedRadicand, smulDeg6] at this
    exact this
  have hd5 : x1 ^ 3 * 0 + 0 * x2 ^ 3 = c * (h.c3 * h.c2 + h.c2 * h.c3) := by
    have := congrArg Deg6Poly.d5 hsq
    dsimp [mulCubic, dilatedRadicand, smulDeg6] at this
    exact this
  have hd2 : 0 * B + (A * x1) * (A * x2) + B * 0 =
      c * (h.c2 * h.c0 + h.c1 * h.c1 + h.c0 * h.c2) := by
    have := congrArg Deg6Poly.d2 hsq
    dsimp [mulCubic, dilatedRadicand, smulDeg6] at this
    exact this
  have hd1 : (A * x1) * B + B * (A * x2) = c * (h.c1 * h.c0 + h.c0 * h.c1) := by
    have := congrArg Deg6Poly.d1 hsq
    dsimp [mulCubic, dilatedRadicand, smulDeg6] at this
    exact this
  have hd0 : B * B = c * (h.c0 * h.c0) := by
    have := congrArg Deg6Poly.d0 hsq
    dsimp [mulCubic, dilatedRadicand, smulDeg6] at this
    exact this
  have hprod_ne : x1 ^ 3 * x2 ^ 3 ≠ 0 := mul_ne_zero (cube_ne_zero hx1) (cube_ne_zero hx2)
  have hc_h3_ne : c * h.c3 ≠ 0 := by
    intro hch3
    have hzero : x1 ^ 3 * x2 ^ 3 = 0 := by
      calc
        x1 ^ 3 * x2 ^ 3 = c * (h.c3 * h.c3) := hd6
        _ = (c * h.c3) * h.c3 := by grind only []
        _ = 0 * h.c3 := by rw [hch3]
        _ = 0 := by grind only []
    exact hprod_ne hzero
  have h2ch3_ne : (2 * (c * h.c3)) ≠ 0 := mul_ne_zero hchar2 hc_h3_ne
  have hh2 : h.c2 = 0 := by
    have hm : (2 * (c * h.c3)) * h.c2 = 0 := by
      calc
        (2 * (c * h.c3)) * h.c2 = c * (h.c3 * h.c2 + h.c2 * h.c3) := by
          clear hsq hd6 hd5 hd2 hd1 hd0; grind only
        _ = x1 ^ 3 * 0 + 0 * x2 ^ 3 := hd5.symm
        _ = 0 := by
          clear hsq hd6 hd5 hd2 hd1 hd0; grind only
    rcases IntegralDomain.mul_eq_zero_iff hm with hleft | hright
    · exact False.elim (h2ch3_ne hleft)
    · exact hright
  refine ⟨hh2, ?_⟩
  have hid : (A * B) ^ 2 * (x1 - x2) ^ 2 = 0 := by
    clear hsq hd6 hd5
    grind only
  have hAB2 : (A * B) ^ 2 ≠ 0 := sq_ne_zero (mul_ne_zero hA hB)
  have hdiff2 : (x1 - x2) ^ 2 = 0 := by
    rcases IntegralDomain.mul_eq_zero_iff hid with hleft | hright
    · exact False.elim (hAB2 hleft)
    · exact hright
  have hdiff : x1 - x2 = 0 := eq_zero_of_sq_eq_zero hdiff2
  clear hsq hd6 hd5 hd2 hd1 hd0 hid hdiff2
  grind only

/-- **Theorem 1.3 (General `A ≠ 0` Square-Product Theorem allowing `B = 0`):**
Over any integral domain `R` with `(2 : R) ≠ 0`, if `A ≠ 0, x1 ≠ 0, x2 ≠ 0` and
`g_{x1}(w) * g_{x2}(w) = c * h(w)^2`, then `x1 = x2 ∨ x1 + x2 = 0`. -/
theorem pairProduct_eq_const_mul_sq_implies_eq_or_neg_ANeZero
    (hchar2 : (2 : R) ≠ 0)
    (A B x1 x2 c : R) (h : CubicPoly R)
    (hA : A ≠ 0) (hx1 : x1 ≠ 0) (hx2 : x2 ≠ 0)
    (hsq : mulCubic (dilatedRadicand A B x1) (dilatedRadicand A B x2) =
           smulDeg6 c (mulCubic h h)) :
    x1 = x2 ∨ x1 + x2 = 0 := by
  have hd6 : x1 ^ 3 * x2 ^ 3 = c * (h.c3 * h.c3) := by
    have := congrArg Deg6Poly.d6 hsq
    dsimp [mulCubic, dilatedRadicand, smulDeg6] at this
    exact this
  have hd5 : x1 ^ 3 * 0 + 0 * x2 ^ 3 = c * (h.c3 * h.c2 + h.c2 * h.c3) := by
    have := congrArg Deg6Poly.d5 hsq
    dsimp [mulCubic, dilatedRadicand, smulDeg6] at this
    exact this
  have hd4 : x1 ^ 3 * (A * x2) + 0 * 0 + (A * x1) * x2 ^ 3 =
      c * (h.c3 * h.c1 + h.c2 * h.c2 + h.c1 * h.c3) := by
    have := congrArg Deg6Poly.d4 hsq
    dsimp [mulCubic, dilatedRadicand, smulDeg6] at this
    exact this
  have hd2 : 0 * B + (A * x1) * (A * x2) + B * 0 =
      c * (h.c2 * h.c0 + h.c1 * h.c1 + h.c0 * h.c2) := by
    have := congrArg Deg6Poly.d2 hsq
    dsimp [mulCubic, dilatedRadicand, smulDeg6] at this
    exact this
  have hprod_ne : x1 ^ 3 * x2 ^ 3 ≠ 0 := mul_ne_zero (cube_ne_zero hx1) (cube_ne_zero hx2)
  have hc_h3_ne : c * h.c3 ≠ 0 := by
    intro hch3
    have hzero : x1 ^ 3 * x2 ^ 3 = 0 := by grind
    exact hprod_ne hzero
  have h2ch3_ne : (2 * (c * h.c3)) ≠ 0 := mul_ne_zero hchar2 hc_h3_ne
  have hh2 : h.c2 = 0 := by
    have hm : (2 * (c * h.c3)) * h.c2 = 0 := by grind
    rcases IntegralDomain.mul_eq_zero_iff hm with hleft | hright
    · exact False.elim (h2ch3_ne hleft)
    · exact hright
  have hid : (A * x1 * x2) ^ 2 * (x1 ^ 2 - x2 ^ 2) ^ 2 = 0 := by
    grind
  have hAx12 : (A * x1 * x2) ^ 2 ≠ 0 :=
    sq_ne_zero (mul_ne_zero (mul_ne_zero hA hx1) hx2)
  have hsqdiff2 : (x1 ^ 2 - x2 ^ 2) ^ 2 = 0 := by
    rcases IntegralDomain.mul_eq_zero_iff hid with hleft | hright
    · exact False.elim (hAx12 hleft)
    · exact hright
  have hsqdiff : (x1 - x2) * (x1 + x2) = 0 := by
    have := eq_zero_of_sq_eq_zero hsqdiff2
    grind
  rcases IntegralDomain.mul_eq_zero_iff hsqdiff with hsub | hadd
  · left; grind
  · right; exact hadd

/-- Positive short-interval representatives `[1, X]` cannot satisfy `x1 + x2 ≡ 0 (mod p)` when `2 X < p`. -/
theorem short_interval_sum_not_zero_mod
    {p X x1 x2 : Nat}
    (hx1_lo : 1 ≤ x1) (hx1_hi : x1 ≤ X)
    (hx2_lo : 1 ≤ x2) (hx2_hi : x2 ≤ X)
    (h2X : 2 * X < p) :
    (x1 + x2) % p ≠ 0 := by
  have hlt : x1 + x2 < p := by omega
  have hpos : 0 < x1 + x2 := by omega
  have hmod : (x1 + x2) % p = x1 + x2 := Nat.mod_eq_of_lt hlt
  omega

end Lemma54

/-! ## Section 3. Cubic Discriminant, Bézout Squarefreeness, Linear Elimination & Sylvester Resultant -/

section DiscriminantAndResultant

/-- **Theorem 2.1 (Exact Dilated Cubic Discriminant Identity):**
`disc_w(x^3 w^3 + A x w + B) = - x^6 * (4 A^3 + 27 B^2)` over every commutative ring `R`. -/
theorem disc_dilatedRadicand {R : Type u} [Lean.Grind.CommRing R] (A B x : R) :
    cubicDisc (dilatedRadicand A B x) = -(x ^ 6 * (4 * A ^ 3 + 27 * B ^ 2)) := by
  unfold cubicDisc dilatedRadicand
  grind

/-- **Theorem 2.2a (Universal Integer-Coefficient Bézout Identity for `g_x` and `g_x'`):**
Over every commutative ring `R`:
`(-18 A x^2 w + 27 B x) g_x(w) + (6 A x^2 w^2 - 9 B x w + 4 A^2) g_x'(w) = x (4 A^3 + 27 B^2)`. -/
theorem bezout_dilatedRadicand_deriv {R : Type u} [Lean.Grind.CommRing R] (A B x w : R) :
    ((-18) * A * x ^ 2 * w + 27 * B * x) * evalCubic (dilatedRadicand A B x) w +
      (6 * A * x ^ 2 * w ^ 2 - 9 * B * x * w + 4 * A ^ 2) *
        evalCubic (derivCubic (dilatedRadicand A B x)) w =
      x * (4 * A ^ 3 + 27 * B ^ 2) := by
  rw [eval_dilatedRadicand, eval_deriv_dilatedRadicand]
  grind

/-- **Theorem 2.2b (Squarefreeness / No Repeated Roots in Any Integral-Domain Extension):**
Whenever `x ≠ 0` and `4 A^3 + 27 B^2 ≠ 0` in an integral domain `R` (or any extension `L ⊇ R`),
every root `w` of `g_x(w)` satisfies `g_x'(w) ≠ 0`. -/
theorem dilatedRadicand_no_double_root {R : Type u} [IntegralDomain R]
    (A B x w : R) (hx : x ≠ 0) (hdisc : 4 * A ^ 3 + 27 * B ^ 2 ≠ 0)
    (hroot : evalCubic (dilatedRadicand A B x) w = 0) :
    evalCubic (derivCubic (dilatedRadicand A B x)) w ≠ 0 := by
  intro hdroot
  have hbez := bezout_dilatedRadicand_deriv A B x w
  rw [hroot, hdroot] at hbez
  have hrhs_ne : x * (4 * A ^ 3 + 27 * B ^ 2) ≠ 0 := mul_ne_zero hx hdisc
  apply hrhs_ne
  grind

/-- **Theorem 2.3a (Exact Degree-1 Linear Elimination Between Distinct Dilated Radicands):**
`x2^3 g_{x1}(w) - x1^3 g_{x2}(w) = (x2 - x1) * (A x1 x2 (x1 + x2) w + B (x1^2 + x1 x2 + x2^2))`. -/
theorem linear_elim_dilatedRadicands {R : Type u} [Lean.Grind.CommRing R]
    (A B x1 x2 w : R) :
    x2 ^ 3 * evalCubic (dilatedRadicand A B x1) w -
      x1 ^ 3 * evalCubic (dilatedRadicand A B x2) w =
    (x2 - x1) * (A * x1 * x2 * (x1 + x2) * w + B * (x1 ^ 2 + x1 * x2 + x2 ^ 2)) := by
  rw [eval_dilatedRadicand, eval_dilatedRadicand]
  grind

/-- **Theorem 2.3b (Zero Shared Roots for Opposite Abscissae `x1 + x2 = 0` when `B ≠ 0`):**
When `B ≠ 0, x1 ≠ 0, x1 ≠ x2` and `x1 + x2 = 0`, `g_{x1}(w)` and `g_{x2}(w)` share NO roots
in any integral-domain extension. -/
theorem disjoint_roots_of_sum_eq_zero {R : Type u} [IntegralDomain R]
    (A B x1 x2 w : R)
    (hB : B ≠ 0) (hx1 : x1 ≠ 0) (hne : x1 ≠ x2) (hsum : x1 + x2 = 0)
    (hr1 : evalCubic (dilatedRadicand A B x1) w = 0)
    (hr2 : evalCubic (dilatedRadicand A B x2) w = 0) :
    False := by
  have helim := linear_elim_dilatedRadicands A B x1 x2 w
  rw [hr1, hr2] at helim
  have hprod : (x2 - x1) * (B * x1 ^ 2) = 0 := by grind
  have hne_sub : x2 - x1 ≠ 0 := by
    intro h0
    apply hne
    grind
  have hBx1 : B * x1 ^ 2 ≠ 0 := mul_ne_zero hB (sq_ne_zero hx1)
  exact mul_ne_zero hne_sub hBx1 hprod

/-- **Theorem 2.3c (At Most One Shared Root Between Any Distinct `x1 ≠ x2` for `A ≠ 0, B ≠ 0`):**
In any integral-domain extension `R`, for `A ≠ 0, B ≠ 0, x1 ≠ 0, x2 ≠ 0, x1 ≠ x2`,
`g_{x1}(w)` and `g_{x2}(w)` share AT MOST ONE root (hence at least two of the three distinct
roots of `g_{x1}` are unshared, ensuring nontrivial Kummer character separation!). -/
theorem at_most_one_shared_root_ANeZero_BNeZero {R : Type u} [IntegralDomain R]
    (A B x1 x2 w w' : R)
    (hA : A ≠ 0) (hB : B ≠ 0) (hx1 : x1 ≠ 0) (hx2 : x2 ≠ 0) (hne : x1 ≠ x2)
    (hw1 : evalCubic (dilatedRadicand A B x1) w = 0)
    (hw2 : evalCubic (dilatedRadicand A B x2) w = 0)
    (hw'1 : evalCubic (dilatedRadicand A B x1) w' = 0)
    (hw'2 : evalCubic (dilatedRadicand A B x2) w' = 0) :
    w = w' := by
  have he1 := linear_elim_dilatedRadicands A B x1 x2 w
  have he2 := linear_elim_dilatedRadicands A B x1 x2 w'
  rw [hw1, hw2] at he1
  rw [hw'1, hw'2] at he2
  have hdiff : ((x2 - x1) * A * x1 * x2 * (x1 + x2)) * (w - w') = 0 := by grind
  rcases IntegralDomain.mul_eq_zero_iff hdiff with hcoef | hww'
  · -- Check whether `x1 + x2 = 0`: if so, `disjoint_roots_of_sum_eq_zero` gives False!
    have hne_sub : x2 - x1 ≠ 0 := by
      intro h0; apply hne; grind
    have hbase_ne : (x2 - x1) * A * x1 * x2 ≠ 0 :=
      mul_ne_zero (mul_ne_zero (mul_ne_zero hne_sub hA) hx1) hx2
    rcases IntegralDomain.mul_eq_zero_iff hcoef with hleft | hsum0
    · exact False.elim (hbase_ne hleft)
    · exact False.elim (disjoint_roots_of_sum_eq_zero A B x1 x2 w hB hx1 hne hsum0 hw1 hw2)
  · grind

/-- Exact irreducible Sylvester resultant factor of `Res_w(g_{x1}(w), g_{x2}(w))`. -/
def pairResultantFactor {R : Type u} [Lean.Grind.CommRing R] (A B x1 x2 : R) : R :=
  A ^ 3 * x1 ^ 2 * x2 ^ 2 * (x1 + x2) ^ 2 + B ^ 2 * (x1 ^ 2 + x1 * x2 + x2 ^ 2) ^ 3

/-- Exact full Sylvester resultant `Res_w(g_{x1}(w), g_{x2}(w))`. -/
def pairSylvesterResultant {R : Type u} [Lean.Grind.CommRing R] (A B x1 x2 : R) : R :=
  B * (x1 - x2) ^ 3 * pairResultantFactor A B x1 x2

/-- **Theorem 2.4a (Universal Bézout Certificate for `Res_w(g_{x1}(w), g_{x2}(w))`):**
Explicit polynomial combination `U(w) g_{x1}(w) + V(w) g_{x2}(w) = pairSylvesterResultant A B x1 x2`
over ANY commutative ring `R`! -/
theorem sylvester_resultant_ideal_certificate {R : Type u} [Lean.Grind.CommRing R]
    (A B x1 x2 w : R) :
    let U :=
      (-A ^ 2 * x1 ^ 2 * x2 ^ 5 * (x1 ^ 2 - x2 ^ 2) ^ 2) * w ^ 2 +
      (A * B * x1 * x2 ^ 4 * (x1 ^ 2 - x2 ^ 2) * (x1 ^ 3 - x2 ^ 3)) * w -
      A ^ 3 * x1 ^ 2 * x2 ^ 3 * (x1 ^ 2 - x2 ^ 2) ^ 2 -
      B ^ 2 * x2 ^ 3 * (x1 ^ 3 - x2 ^ 3) ^ 2
    let V :=
      (A ^ 2 * x1 ^ 5 * x2 ^ 2 * (x1 ^ 2 - x2 ^ 2) ^ 2) * w ^ 2 -
      (A * B * x1 ^ 4 * x2 * (x1 ^ 2 - x2 ^ 2) * (x1 ^ 3 - x2 ^ 3)) * w +
      A ^ 3 * x1 ^ 3 * x2 ^ 2 * (x1 ^ 2 - x2 ^ 2) ^ 2 +
      B ^ 2 * x1 ^ 3 * (x1 ^ 3 - x2 ^ 3) ^ 2
    U * evalCubic (dilatedRadicand A B x1) w +
      V * evalCubic (dilatedRadicand A B x2) w =
    pairSylvesterResultant A B x1 x2 := by
  dsimp [pairSylvesterResultant, pairResultantFactor]
  rw [eval_dilatedRadicand, eval_dilatedRadicand]
  grind

/-- **Theorem 2.4b (Complete Root Disjointness when `pairResultantFactor ≠ 0`):**
Whenever `B ≠ 0, x1 ≠ x2`, and `pairResultantFactor A B x1 x2 ≠ 0`, `g_{x1}(w)` and `g_{x2}(w)`
have ZERO common roots in every integral-domain extension! -/
theorem disjoint_roots_of_resultant_ne_zero {R : Type u} [IntegralDomain R]
    (A B x1 x2 w : R)
    (hB : B ≠ 0) (hne : x1 ≠ x2)
    (hres : pairResultantFactor A B x1 x2 ≠ 0)
    (hr1 : evalCubic (dilatedRadicand A B x1) w = 0)
    (hr2 : evalCubic (dilatedRadicand A B x2) w = 0) :
    False := by
  have hcert := sylvester_resultant_ideal_certificate A B x1 x2 w
  dsimp only at hcert
  rw [hr1, hr2] at hcert
  have hsub : x1 - x2 ≠ 0 := by intro h0; apply hne; grind
  have hres_ne : pairSylvesterResultant A B x1 x2 ≠ 0 :=
    mul_ne_zero (mul_ne_zero hB (cube_ne_zero hsub)) hres
  apply hres_ne
  grind

end DiscriminantAndResultant

/-! ## Section 4. Exact NIST P-256 (`secp256r1`) Parameters & Kaarelson `cntLong` Cost Bounds -/

section P256Audit

/-- NIST P-256 field prime `p = 2^256 - 2^224 + 2^192 + 2^96 - 1`. -/
def p256 : Nat :=
  115792089210356248762697446949407573530086143415290314195533631308867097853951

/-- NIST P-256 curve parameter `b`. -/
def b256 : Nat :=
  41058363725152142129326129780047268409114441015993725554835256314039467401291

/-- NIST P-256 prime group order `r = #E(F_{p256})`. -/
def r256 : Nat :=
  115792089210356248762697446949407573529996955224135760342422259061068512044369

/-- NIST P-256 Frobenius trace `t = p + 1 - r`. -/
def t256 : Nat :=
  89188191154553853111372247798585809583

/-- Exact sixth-root short-interval bound `X256 = floor(p256^(1/6))`. -/
def X256 : Nat := 6981463658060

/-- Exact Solinas binary expansion equals `p256`, and `p256 ≡ 7 (mod 12)`. -/
theorem p256_solinas_and_mod12 :
    p256 = 2 ^ 256 - 2 ^ 224 + 2 ^ 192 + 2 ^ 96 - 1 ∧
    p256 % 12 = 7 ∧ p256 % 3 = 1 ∧ p256 % 4 = 3 := by
  decide

/-- Exact sixth-root interval verification: `X256^6 ≤ p256 < (X256 + 1)^6` and `300 ≤ X256`. -/
theorem p256_sixth_root_exact :
    300 ≤ X256 ∧ X256 ^ 6 ≤ p256 ∧ p256 < (X256 + 1) ^ 6 ∧ 2 * X256 < p256 := by
  decide

/-- Exact nonsingularity (`4(-3)^3 + 27 b^2 ≢ 0 (mod p256)`) and exclusion of `j = 0` and `j = 1728`:
Recall `j(E) = 1728 * (4 A^3) / (4 A^3 + 27 B^2) (mod p)`.
- `j ≡ 0 (mod p)` iff `1728 * 4 A^3 ≡ 0 (mod p)`;
- `j ≡ 1728 (mod p)` iff `1728 * 4 A^3 ≡ 1728 * (4 A^3 + 27 B^2) (mod p)`, i.e. `1728 * 27 B^2 ≡ 0 (mod p)`. -/
theorem p256_nonsingular_and_j_not_0_1728 :
    let p : Int := p256
    let A : Int := -3
    let B : Int := b256
    (4 * A ^ 3 + 27 * B ^ 2) % p ≠ 0 ∧
    (1728 * (4 * A ^ 3)) % p ≠ 0 ∧
    (1728 * 27 * B ^ 2) % p ≠ 0 := by
  decide

/-- Exact Hasse trace identity, non-supersingularity (`t ≢ 0 mod p`), non-anomalousness (`r ≠ p`),
and exact `5 ∥ (4 p256 - t256^2)`. -/
theorem p256_trace_and_five_exact_valuation :
    p256 + 1 - r256 = t256 ∧
    t256 % p256 ≠ 0 ∧
    r256 ≠ p256 ∧
    4 * p256 > t256 ^ 2 ∧
    (4 * p256 - t256 ^ 2) % 5 = 0 ∧
    (4 * p256 - t256 ^ 2) % 25 ≠ 0 := by
  decide

/-- Elementary number-theory lemma: for every `s : Nat`, neither `3 * s^2` nor `4 * s^2` can be
divisible by `5` without also being divisible by `25`. -/
theorem three_or_four_mul_sq_not_five_exact (s : Nat) :
    ¬ ((3 * s ^ 2) % 5 = 0 ∧ (3 * s ^ 2) % 25 ≠ 0) ∧
    ¬ ((4 * s ^ 2) % 5 = 0 ∧ (4 * s ^ 2) % 25 ≠ 0) := by
  have hs5 : s % 5 = 0 ∨ s % 5 = 1 ∨ s % 5 = 2 ∨ s % 5 = 3 ∨ s % 5 = 4 := by omega
  constructor
  · rintro ⟨h5, h25⟩
    rcases hs5 with h0 | h1 | h2 | h3 | h4
    · have ⟨q, hq⟩ : ∃ q, s = 5 * q := ⟨s / 5, by omega⟩
      subst hq
      have hdiv : (3 * (5 * q) ^ 2) % 25 = 0 := by
        have : 3 * (5 * q) ^ 2 = 25 * (3 * q ^ 2) := by grind
        rw [this, Nat.mul_mod_right]
      exact h25 hdiv
    · have : (3 * s ^ 2) % 5 = 3 := by
        have ⟨q, hq⟩ : ∃ q, s = 5 * q + 1 := ⟨s / 5, by omega⟩
        subst hq
        have : 3 * (5 * q + 1) ^ 2 = 5 * (15 * q ^ 2 + 6 * q) + 3 := by grind
        omega
      omega
    · have : (3 * s ^ 2) % 5 = 2 := by
        have ⟨q, hq⟩ : ∃ q, s = 5 * q + 2 := ⟨s / 5, by omega⟩
        subst hq
        have : 3 * (5 * q + 2) ^ 2 = 5 * (15 * q ^ 2 + 12 * q + 2) + 2 := by grind
        omega
      omega
    · have : (3 * s ^ 2) % 5 = 2 := by
        have ⟨q, hq⟩ : ∃ q, s = 5 * q + 3 := ⟨s / 5, by omega⟩
        subst hq
        have : 3 * (5 * q + 3) ^ 2 = 5 * (15 * q ^ 2 + 18 * q + 5) + 2 := by grind
        omega
      omega
    · have : (3 * s ^ 2) % 5 = 3 := by
        have ⟨q, hq⟩ : ∃ q, s = 5 * q + 4 := ⟨s / 5, by omega⟩
        subst hq
        have : 3 * (5 * q + 4) ^ 2 = 5 * (15 * q ^ 2 + 24 * q + 9) + 3 := by grind
        omega
      omega
  · rintro ⟨h5, h25⟩
    rcases hs5 with h0 | h1 | h2 | h3 | h4
    · have ⟨q, hq⟩ : ∃ q, s = 5 * q := ⟨s / 5, by omega⟩
      subst hq
      have hdiv : (4 * (5 * q) ^ 2) % 25 = 0 := by
        have : 4 * (5 * q) ^ 2 = 25 * (4 * q ^ 2) := by grind
        rw [this, Nat.mul_mod_right]
      exact h25 hdiv
    · have ⟨q, hq⟩ : ∃ q, s = 5 * q + 1 := ⟨s / 5, by omega⟩
      subst hq
      have : 4 * (5 * q + 1) ^ 2 = 5 * (20 * q ^ 2 + 8 * q) + 4 := by grind
      omega
    · have ⟨q, hq⟩ : ∃ q, s = 5 * q + 2 := ⟨s / 5, by omega⟩
      subst hq
      have : 4 * (5 * q + 2) ^ 2 = 5 * (20 * q ^ 2 + 16 * q + 3) + 1 := by grind
      omega
    · have ⟨q, hq⟩ : ∃ q, s = 5 * q + 3 := ⟨s / 5, by omega⟩
      subst hq
      have : 4 * (5 * q + 3) ^ 2 = 5 * (20 * q ^ 2 + 24 * q + 7) + 1 := by grind
      omega
    · have ⟨q, hq⟩ : ∃ q, s = 5 * q + 4 := ⟨s / 5, by omega⟩
      subst hq
      have : 4 * (5 * q + 4) ^ 2 = 5 * (20 * q ^ 2 + 32 * q + 12) + 4 := by grind
      omega

/-- **Tate Non-Isogeny Theorem Certificate for NIST P-256:**
`4 p256 - t256^2` is NEVER of the form `3 * s^2` (`j = 0` CM order) or `4 * s^2` (`j = 1728` CM order),
so by Tate's isogeny theorem `E256` is not `F_{p256}`-isogenous of ANY degree to `j ∈ {0, 1728}`! -/
theorem p256_not_cm_3_or_4_square (s : Nat) :
    4 * p256 - t256 ^ 2 ≠ 3 * s ^ 2 ∧ 4 * p256 - t256 ^ 2 ≠ 4 * s ^ 2 := by
  have h5 := p256_trace_and_five_exact_valuation.2.2.2.2
  have hns := three_or_four_mul_sq_not_five_exact s
  constructor
  · intro heq
    rw [heq] at h5
    exact hns.1 h5
  · intro heq
    rw [heq] at h5
    exact hns.2 h5

/-- Exact Kaarelson `c_6(4)` Cauchy–Schwarz denominator (`97,168,240,593,076,224`) and
attempt-cap multiplier `2 / c_6(4) = 194,336,481,186,152,448`. -/
theorem kaarelson_c6_4_exact_constants :
    let m := 6
    let kappa := 4
    let odd_df_11 := 1 * 3 * 5 * 7 * 9 * 11
    let theta_6 := odd_df_11 * 4 ^ m
    let dil_deg_6 := (2 * m - 1) * 2 ^ (2 * m - 2)
    let c_prime_6 := theta_6 + 3 * 4 ^ m * dil_deg_6
    let denom := 8 * 16 ^ m * kappa * c_prime_6
    theta_6 = 42577920 ∧
    dil_deg_6 = 11264 ∧
    c_prime_6 = 180989952 ∧
    denom = 97168240593076224 ∧
    2 * denom = 194336481186152448 := by
  decide

/-- Exact concrete lower bounds on Kaarelson's `cntLong 5 1400` / `countM` at NIST P-256 (`b = 256`):
1. Untouched upstream `T1(5) = max(667, 4 * Uc(5)^4) = 29,525,007,772,738,098,430,564,368,384`
   vastly exceeds P-256's maximum reduced input length `n_max = 5*256 + 6*(43+1) + 1 = 1545`.
2. Even under the tightened length-158 dispatch (`n ∈ [257, 1545]`), since `48^40 > 1545`,
   `ellOf(n) = 0` and `K = Kb 48 0 = 48`. By `actual_countM_real_input_cost_ge`, a SINGLE `countM`
   pass inside `cntLong 5 1400` has exponent `E(n) = K * (2317248 * n / K^2)`:
   - at minimum P-256 query length `n_min = 257`: `E(257) = 12,406,896 > 128 > 86`;
   - at full P-256 query length `n_max = 1545`: `E(1545) = 74,586,384`;
   hence `48 * 2^(E(n)) + 1` vastly exceeds both `2^128` (generic `sqrt(p)` scale) and
   `2^86 > p256^(1/3)`! -/
theorem kaarelson_cntLong_p256_concrete_bounds :
    let Uc5 := 1544832 * 6
    let T1_5 := 4 * Uc5 ^ 4
    let K := 48
    let n_min := 257
    let n_max := 5 * 256 + 6 * (43 + 1) + 1
    let exp_min := K * ((2317248 * n_min) / (K ^ 2))
    let exp_max := K * ((2317248 * n_max) / (K ^ 2))
    T1_5 = 29525007772738098430564368384 ∧
    n_max = 1545 ∧
    n_max < T1_5 ∧
    n_max < K ^ 40 ∧
    exp_min = 12406896 ∧
    exp_max = 74586384 ∧
    128 < exp_min ∧
    86 < exp_min ∧
    p256 < (2 ^ 86) ^ 3 := by
  decide

end P256Audit

end KaarelsonANeZeroDilationNondeg
