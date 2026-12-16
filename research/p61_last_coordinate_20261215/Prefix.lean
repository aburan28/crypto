import Projection
import Mathlib.Algebra.BigOperators.Fin

namespace LastCoordinate
variable {F G : Type*} [Field F] [AddCommGroup G] {s : Finset F}

abbrev Event (s : Finset F) := F × (Fin 7 → s × F) × (Fin 7 → s × F)

def head13 (e : Event s) : Fin 13 → F :=
  Fin.append (fun i : Fin 7 => (e.2.1 i).2) (fun j : Fin 6 => -(e.2.2 j.castSucc).2)

/-- Only the last letters in this fiber need distinguishable group values. -/
theorem head_inj (S : Finset (Event s)) (i : WordEnergy.Family.Labels s)
    (a : F) (g : s × F → G)
    (gi : ∀ e ∈ S, ∀ f ∈ S, g (e.2.2 (Fin.last 6)) = g (f.2.2 (Fin.last 6)) →
      e.2.2 (Fin.last 6) = f.2.2 (Fin.last 6))
    (fixed : ∀ e ∈ S, e.1 = a)
    (labels : ∀ e ∈ S, (fun k => (e.2.1 k).1) = i.1 ∧ (fun k => (e.2.2 k).1) = i.2)
    (eq : ∀ e ∈ S, (∑ k, g (e.2.1 k)) = ∑ k, g (e.2.2 k)) :
    Set.InjOn head13 (S : Set (Event s)) := by
  intro e he f hf h
  have left : e.2.1 = f.2.1 := by
    funext k
    refine Prod.ext (congrFun ((labels e he).1.trans (labels f hf).1.symm) k) ?_
    simpa only [head13, Fin.append_left] using congrFun h (Fin.castAdd 6 k)
  have right (j : Fin 6) : e.2.2 j.castSucc = f.2.2 j.castSucc := by
    refine Prod.ext (congrFun ((labels e he).2.trans (labels f hf).2.symm) j.castSucc) ?_
    simpa only [head13, Fin.append_right, neg_inj] using congrFun h (Fin.natAdd 7 j)
  refine Prod.ext ((fixed e he).trans (fixed f hf).symm) (Prod.ext left ?_)
  funext k
  refine Fin.lastCases ?_ right k
  apply gi e he f hf
  have sums : (∑ j, g (e.2.2 j)) = ∑ j, g (f.2.2 j) := by
    rw [← eq e he, ← eq f hf, left]
  rw [Fin.sum_univ_castSucc, Fin.sum_univ_castSucc (fun j => g (f.2.2 j))] at sums
  simp only [right, add_right_inj] at sums
  exact sums

end LastCoordinate

#print axioms LastCoordinate.head_inj
