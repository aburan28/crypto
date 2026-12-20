import Mathlib.Algebra.Group.Subgroup.Defs
import Mathlib.Tactic
import H116FiberTrace

/-!
# H117 quadratic trace-fiber relative holonomy

Translation by a fixed rational half identifies a quadratic trace fiber with
the anti-fixed subgroup.  The corresponding Frobenius displacement is minus
twice the translated point.  These statements concern the complete fiber;
they deliberately say nothing about a coordinate-dependent section.
-/

namespace H117RelativeHolonomy

variable {A : Type*} [AddCommGroup A]

/-- Translating a point in the trace fiber by its fixed rational half produces
an anti-fixed point. -/
theorem traceFiber_to_antiFixed (sigma : A →+ A) {P R : A}
    (hR : sigma R = R) (htrace : P + sigma P = R + R) :
    sigma (P - R) = -(P - R) := by
  rw [map_sub, hR]
  have hsum : sigma P + P = R + R := by
    simpa [add_comm] using htrace
  have hP : sigma P = R + R - P := by
    exact eq_sub_of_add_eq hsum
  rw [hP]
  abel

/-- Adding a fixed rational half to an anti-fixed point lands in its trace
fiber. -/
theorem antiFixed_to_traceFiber (sigma : A →+ A) {T R : A}
    (hR : sigma R = R) (hanti : sigma T = -T) :
    (T + R) + sigma (T + R) = R + R := by
  rw [map_add, hR, hanti]
  abel

/-- Relative Frobenius holonomy is minus twice the translated anti-fixed
point. -/
theorem relativeHolonomy_eq_neg_two (sigma : A →+ A) {P R : A}
    (hR : sigma R = R) (htrace : P + sigma P = R + R) :
    sigma P - P = -(P - R) - (P - R) := by
  have hanti := traceFiber_to_antiFixed sigma hR htrace
  calc
    sigma P - P = sigma (P - R) - (P - R) := by
      rw [map_sub, hR]
      abel
    _ = -(P - R) - (P - R) := by rw [hanti]

/-- Translation by a fixed rational half is an explicit equivalence between
the trace fiber and the anti-fixed subgroup. -/
def traceFiberEquivAntiFixed (sigma : A →+ A) (R : A) (hR : sigma R = R) :
    {P : A // P + sigma P = R + R} ≃ {T : A // sigma T = -T} where
  toFun P := ⟨P.1 - R, traceFiber_to_antiFixed sigma hR P.2⟩
  invFun T := ⟨T.1 + R, antiFixed_to_traceFiber sigma hR T.2⟩
  left_inv P := by
    apply Subtype.ext
    simp
  right_inv T := by
    apply Subtype.ext
    simp

/-- Under the explicit equivalence, complete-fiber holonomy depends only on
the anti-fixed coordinate and not on the rational half. -/
theorem completeFiber_holonomy_factorization (sigma : A →+ A)
    (R : A) (hR : sigma R = R)
    (P : {P : A // P + sigma P = R + R}) :
    sigma P.1 - P.1 =
      -(traceFiberEquivAntiFixed sigma R hR P).1 -
        (traceFiberEquivAntiFixed sigma R hR P).1 := by
  exact relativeHolonomy_eq_neg_two sigma hR P.2

/-- Relative Frobenius holonomy is equivariant for point negation.  On an
elliptic curve, taking an x-coordinate after this identity removes the sign. -/
theorem relativeHolonomy_negation (sigma : A →+ A) (P : A) :
    sigma (-P) - (-P) = -(sigma P - P) := by
  simp [sub_eq_add_neg, add_comm]

/-- A negation-equivariant holonomy followed by a negation-invariant
character cannot decode scalar parity on an odd-order orbit.  The hypotheses
leave the concrete coordinate selector and character explicit. -/
theorem negEquivariantHolonomy_binaryDecoder_pair_failure
    {G H B : Type*} [AddCommGroup G] [AddCommGroup H]
    (P : G) (n k : ℕ) (holonomy : G → H) (character : H → B)
    (decode : B → ℕ) (hn : n % 2 = 1) (hk : k ≤ n)
    (hnP : n • P = 0) (hholonomy : ∀ Q, holonomy (-Q) = -holonomy Q)
    (hcharacter : ∀ h, character (-h) = character h) :
    decode (character (holonomy (k • P))) ≠ k % 2 ∨
      decode (character (holonomy ((n - k) • P))) ≠ (n - k) % 2 := by
  apply H116FiberTrace.negInvariant_binaryDecoder_pair_failure
    P n k (fun Q => character (holonomy Q)) decode hn hk hnP
  intro Q
  rw [hholonomy Q, hcharacter]

end H117RelativeHolonomy

#print axioms H117RelativeHolonomy.traceFiber_to_antiFixed
#print axioms H117RelativeHolonomy.antiFixed_to_traceFiber
#print axioms H117RelativeHolonomy.relativeHolonomy_eq_neg_two
#print axioms H117RelativeHolonomy.traceFiberEquivAntiFixed
#print axioms H117RelativeHolonomy.completeFiber_holonomy_factorization
#print axioms H117RelativeHolonomy.relativeHolonomy_negation
#print axioms H117RelativeHolonomy.negEquivariantHolonomy_binaryDecoder_pair_failure
