import Mathlib.Algebra.Polynomial.Eval.Defs
import Mathlib.Tactic.Ring

/-!
# Algebraic obligations for the elliptic-normal section locator

These two generic lemmas certify only the norm identity and the implication
from polynomial divisibility to vanishing at a root.  They do not formalize
the Riemann--Roch completeness bridge or an ECDLP complexity claim.
-/

namespace EllipticNormalSection

variable {R : Type*} [CommRing R]

/-- The product of a section and its hyperelliptic conjugate is its norm. -/
theorem section_norm_identity (A B y f : R) (hy : y * y = f) :
    (A + y * B) * (A - y * B) = A * A - f * (B * B) := by
  calc
    (A + y * B) * (A - y * B) = A * A - (y * y) * (B * B) := by ring
    _ = A * A - f * (B * B) := by rw [hy]

/-- A root of a polynomial remains a root of every polynomial it divides. -/
theorem eval_eq_zero_of_dvd (q h : Polynomial R) (x : R)
    (hdiv : q ∣ h) (hroot : q.eval x = 0) : h.eval x = 0 := by
  obtain ⟨k, rfl⟩ := hdiv
  simp [Polynomial.eval_mul, hroot]

end EllipticNormalSection

#print axioms EllipticNormalSection.section_norm_identity
#print axioms EllipticNormalSection.eval_eq_zero_of_dvd
