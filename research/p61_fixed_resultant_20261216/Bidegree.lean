import ResultantWidth
import SwapWidth

noncomputable section
namespace FixedResultant
open Polynomial
variable {R : Type} [CommRing R]

/-- Independent budgets for the output variable and the parameter. -/
def Box (f : Polynomial R[X]) (d b : ℕ) : Prop :=
  f.natDegree ≤ d ∧ ∀ i, (f.coeff i).natDegree ≤ b

theorem boxResultant (f g : Polynomial (Polynomial R[X])) (m n a b c d : ℕ)
    (left : ∀ i, Box (f.coeff i) a b) (right : ∀ i, Box (g.coeff i) c d) :
    Box (resultant f g m n) (m*c+n*a) (m*d+n*b) := by
  refine ⟨resultantWidth f g m n a c (fun i => (left i).1) (fun i => (right i).1), ?_⟩
  rw [← flipWidth, ← resultant_map_map]
  apply resultantWidth
  · intro i
    rw [coeff_map, flipWidth]
    exact (left i).2
  · intro i
    rw [coeff_map, flipWidth]
    exact (right i).2

theorem boxLift (f : Polynomial R[X]) (d b : ℕ) (hf : Box f d b) (i : ℕ) :
    Box ((f.map (C : R[X] →+* Polynomial R[X])).coeff i) 0 b := by
  rw [coeff_map]
  refine ⟨by simp, ?_⟩
  intro j
  rw [coeff_C]
  split
  · exact hf.2 i
  · simp

end FixedResultant
#print axioms FixedResultant.boxResultant
#print axioms FixedResultant.boxLift
