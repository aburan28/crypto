import Obstruction
import Abscissa
import LastSign
import RelativeSigns

noncomputable section
namespace InvariantForm
open WordEnergy.Family IntervalTarget LiftMean LabelRadicals LastCoordinate Polynomial

variable {p h : ℕ} [Fact p.Prime] {A B : ZMod p} [(primary A B).IsElliptic]
    (c : Inputs h A B) (y : (interval p h) → Generic p)
    (sq : ∀ t, y t ^ 2 = algebraMap (ZMod p)[X] (Generic p) (rad A B t.val))
    [DecidableEq (radicalField y)]

/-- The last position is omitted, including its sign. -/
def firstThirteen (t : Slot → interval p h) (b : Slot → Bool) :=
  ∑ j ∈ Finset.univ.erase finalSlot, lift (localY y) (localSq y sq) (t j) (b j)

open scoped Classical in
/-- A sign class is permanent when the generic prefix sum is finite and
its abscissa identically equals the last label times the variable. -/
def permanent (t : Slot → interval p h) (b0 : Slot → Bool) : Finset (Fin 4096) :=
  Finset.univ.filter fun k => ∃ b : Slot → Bool,
    (code (compareBits b0 b)).1 = k ∧ firstThirteen y sq t b ≠ 0 ∧
    (xy (firstThirteen y sq t b)).1 =
      algebraMap (ZMod p)[X] (radicalField y) (C (t finalSlot).val * X)

include c in
/-- A permanent abscissa gives a full zero sum for one of the two
choices at the last position. The prefix signs are unchanged. -/
theorem extendBalance (t : Slot → interval p h) (b : Slot → Bool)
    (nz : firstThirteen y sq t b ≠ 0)
    (hit : (xy (firstThirteen y sq t b)).1 =
      algebraMap (ZMod p)[X] (radicalField y) (C (t finalSlot).val * X)) :
    ∃ b' : Slot → Bool, (∀ j, j ≠ finalSlot → b' j = b j) ∧ ∀ u, net t b' u = 0 := by
  obtain ⟨s, cancel⟩ := sameAbscissa (localY y) (localSq y sq) (t finalSlot) _ nz hit
  let b' : Slot → Bool := Function.update b finalSlot s
  have prior (j : Slot) (hj : j ≠ finalSlot) : b' j = b j := Function.update_of_ne hj s b
  refine ⟨b', prior, genericBalance c y sq t b' ?_⟩
  have eq : firstThirteen y sq t b' = firstThirteen y sq t b := by
    refine Finset.sum_congr rfl fun j hj => ?_
    rw [prior j (Finset.mem_erase.mp hj).1]
  rw [← Finset.sum_erase_add _ _ (Finset.mem_univ finalSlot)]
  change firstThirteen y sq t b' + lift _ _ _ (b' finalSlot) = 0
  rw [eq, show b' finalSlot = s from Function.update_self _ _ _]
  exact cancel

/-- Every observed residual sign class is outside the actual permanent
set. This uses the label list of a single reference event for all tags. -/
theorem fresh (i : Labels (interval p h)) (a : ZMod p)
    (e0 : Event (interval p h)) (he0 : e0 ∈ sample c.family i a)
    (r : (interval p h) → ZMod p) (b0 : Slot → Bool)
    (orientation : ∀ j, (entries e0 j).2 = if b0 j then r (loc e0 j) else -r (loc e0 j)) :
    ∀ e ∈ sample c.family i a,
      (tag head13 (head13 e0) e).1 ∉ permanent y sq (loc e0) b0 := by
  classical
  intro e he bad
  obtain ⟨b, same, nz, hit⟩ := (Finset.mem_filter.mp bad).2
  obtain ⟨R, orient, last⟩ := align c i a e0 he0 r b0 orientation e he b same
  obtain ⟨b', prior, balanced⟩ := extendBalance c y sq (loc e0) b nz hit
  have eq : loc e = loc e0 := by
    have l := LastCoordinate.labels c.family i a e he
    have l0 := LastCoordinate.labels c.family i a e0 he0
    funext j
    cases j with
    | inl k => exact congrFun (l.1.trans l0.1.symm) k
    | inr k => exact congrFun (l.2.trans l0.2.symm) k
  obtain ⟨u,hu⟩ := prefixUnbalanced c i a e he R b'
    (fun j hj => by rw [prior j hj]; exact orient j hj) last
  rw [eq] at hu
  exact hu (balanced u)

end InvariantForm
#print axioms InvariantForm.extendBalance
#print axioms InvariantForm.fresh
