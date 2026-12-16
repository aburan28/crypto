import Ceiling
import Population
import Mathlib.Algebra.BigOperators.Group.Finset.Sigma
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Rat.Cast.Order

namespace WordEnergy

/-- The per-label degree certificates and the two-preimage bound imply
the residual sum required by the population record. The equality of lists
ties the natural counts to the actual model entries, including repeats. -/
theorem average {α : Type*} (xs : List α) (B E C X : α → ℕ)
    (data : ∀ i ∈ xs, Nonempty (Projective.Data 16384 (B i) (E i) (C i) (X i) 229376))
    (h p : ℕ) (size : xs.length = h^14) (gap : h^7 ≤ p-1)
    (es : List (IntervalEnergy.Model (h : ℚ))) (len : es.length = p-1)
    (counts : List ℕ) (bind : es.map IntervalEnergy.Model.R = counts.map (fun n : ℕ => (n : ℚ)))
    (lifts : counts.sum ≤ 2*(xs.map X).sum) :
    (es.map IntervalEnergy.Model.R).sum ≤ (es.length : ℚ)*(14*4^7*(h : ℚ)^7) := by
  have total := Projective.family xs B E C X data h p counts.sum size gap lifts
  rw [bind, ← Nat.cast_list_sum, len]
  exact_mod_cast total

end WordEnergy
#print axioms WordEnergy.average

namespace WordEnergy

/-- Partition each model's events by their common label, then sum per-label bounds.
The event types may differ across models. -/
theorem reindex {U I : Type*} [Fintype I] [DecidableEq I] {V : U → Type*}
    (us : Finset U) (events : ∀ u, Finset (V u)) (label : ∀ u, V u → I) (X : I → ℕ)
    (per : ∀ i, (∑ u ∈ us, ((events u).filter (fun e => label u e = i)).card) ≤ 2*X i) :
    (us.toList.map (fun u => (events u).card)).sum ≤ 2*(Finset.univ.toList.map X).sum := by
  have partition (u : U) : (events u).card =
      ∑ i : I, ((events u).filter (fun e => label u e = i)).card :=
    Finset.card_eq_sum_card_fiberwise (fun _ _ => Finset.mem_univ _)
  rw [Finset.sum_map_toList, Finset.sum_map_toList, Finset.mul_sum]
  simp_rw [partition]
  rw [Finset.sum_comm]
  exact Finset.sum_le_sum fun i _ => per i

end WordEnergy
#print axioms WordEnergy.reindex
