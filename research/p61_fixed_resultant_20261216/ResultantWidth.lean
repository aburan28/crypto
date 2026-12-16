import IntervalOrder
import Mathlib.RingTheory.Polynomial.Resultant.Basic

namespace FixedResultant
open Polynomial

private theorem finBound {d c : ℕ} (f : Fin d → ℕ) (h : ∀ i, f i ≤ c) :
    ∑ i, f i ≤ d * c := by
  simpa using Finset.sum_le_card_nsmul Finset.univ f c (fun i _ => h i)

/-- Each determinant term uses one entry from each of the first `m` columns
of shifted coefficients of `g` and the last `n` columns of shifted coefficients
of `f`. The bound allows zero padding and vanishing leading coefficients. -/
theorem resultantWidth {R : Type} [CommRing R] (f g : Polynomial R[X]) (m n b c : ℕ)
    (hf : ∀ i, (f.coeff i).natDegree ≤ b) (hg : ∀ i, (g.coeff i).natDegree ≤ c) :
    (resultant f g m n).natDegree ≤ m*c + n*b := by
  rw [resultant, Matrix.det_apply']
  apply natDegree_sum_le_of_forall_le
  intro σ _
  refine natDegree_mul_le.trans ?_
  rw [natDegree_intCast, zero_add]
  refine (natDegree_prod_le _ _).trans ?_
  rw [Fin.sum_univ_add]
  apply Nat.add_le_add
  · apply finBound
    intro i
    rw [sylvester, Matrix.of_apply, Fin.addCases_left]
    split
    · exact hg _
    · simp
  · apply finBound
    intro i
    rw [sylvester, Matrix.of_apply, Fin.addCases_right]
    split
    · exact hf _
    · simp

end FixedResultant

#print axioms FixedResultant.resultantWidth
