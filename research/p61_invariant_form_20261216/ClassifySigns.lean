import Fresh
import Reversal

noncomputable section
namespace InvariantForm
open LabelRadicals LiftMean LastCoordinate IntervalTarget Polynomial WordEnergy.Family

open scoped Classical in
/-- A purely finite set of indices. Only the labels, signs and reference
orientation occur in its definition. -/
def balancedClasses {L : Type} [DecidableEq L] (t : Slot → L) (b0 : Slot → Bool) :
    Finset (Fin 4096) :=
  Finset.univ.filter fun k => ∃ b : Slot → Bool, (code (compareBits b0 b)).1 = k ∧
    ∀ u, net t b u = 0

private theorem ignoresLast {b b' : Slot → Bool} (b0 : Slot → Bool)
    (same : ∀ j, j ≠ finalSlot → b' j = b j) : compareBits b0 b' = compareBits b0 b := by
  funext k
  refine Fin.addCases (m := 7) (n := 6) ?_ ?_ k
  · intro j
    simp only [compareBits, Fin.append_left, same (.inl j) (by simp [finalSlot])]
  · intro j
    simp only [compareBits, Fin.append_right, same (.inr j.castSucc)
      (fun e => Fin.castSucc_ne_last j (Sum.inr.inj e))]

variable {p h : ℕ} [Fact p.Prime] {A B : ZMod p} [(primary A B).IsElliptic]
    (c : Inputs h A B)

include c in
/-- Generic persistence is equivalent to the existence of a balanced
completion. This also proves independence from the chosen generic roots. -/
theorem classify (y : (interval p h) → Generic p)
    (sq : ∀ t, y t ^ 2 = algebraMap (ZMod p)[X] (Generic p) (rad A B t.val))
    [DecidableEq (radicalField y)] (t : Slot → interval p h) (b0 : Slot → Bool) :
    permanent y sq t b0 = balancedClasses t b0 := by
  classical
  ext k
  simp only [permanent, balancedClasses, Finset.mem_filter, Finset.mem_univ, true_and]
  constructor
  · rintro ⟨b, hb, nz, hit⟩
    obtain ⟨b', agree, bal⟩ := extendBalance c y sq t b nz hit
    exact ⟨b', by rw [ignoresLast b0 agree, hb], bal⟩
  · rintro ⟨b, hb, bal⟩
    have hz := balancedZero (localY y) (localSq y sq) t b bal
    rw [← Finset.sum_erase_add _ _ (Finset.mem_univ finalSlot)] at hz
    exact ⟨b, hb, cancelsAbove (localY y) (localSq y sq) (t finalSlot)
      (firstThirteen y sq t b) (b finalSlot) hz⟩

theorem avoidsBalanced (i : Labels (interval p h)) (a : ZMod p)
    (e0 : Event (interval p h)) (he0 : e0 ∈ sample c.family i a)
    (r : (interval p h) → ZMod p) (b0 : Slot → Bool)
    (orientation : ∀ j, (entries e0 j).2 = if b0 j then r (loc e0 j) else -r (loc e0 j)) :
    ∀ e ∈ sample c.family i a,
      (tag head13 (head13 e0) e).1 ∉ balancedClasses (loc e0) b0 := by
  classical
  obtain ⟨y,sq⟩ := LabelRadicals.roots h A B
  rw [← classify c y sq]
  exact fresh c y sq i a e0 he0 r b0 orientation

end InvariantForm
#print axioms InvariantForm.classify
#print axioms InvariantForm.avoidsBalanced
