import Mathlib.Algebra.BigOperators.Fin

namespace SetupBits

/-- Position zero is the low bit. -/
def value (L : ℕ) : (Fin L → Bool) ≃ Fin (2^L) :=
  ((Equiv.refl (Fin L)).arrowCongr finTwoEquiv.symm).trans finFunctionFinEquiv

theorem value_eq (L : ℕ) (w : Fin L → Bool) :
    (value L w).val = ∑ i : Fin L, if w i then (2 : ℕ)^i.val else 0 := by
  change (finFunctionFinEquiv (fun i => finTwoEquiv.symm (w i))).val = _
  rw [finFunctionFinEquiv_apply]
  refine Finset.sum_congr rfl fun i _ => ?_
  cases h : w i <;> simp [finTwoEquiv]

def accepted (L N : ℕ) : Finset (Fin L → Bool) :=
  Finset.univ.filter fun w => (value L w).val < N

/-- Exactly one accepted bit string proposes each eligible position. -/
theorem oneWord (L N i : ℕ) (fits : N ≤ 2^L) (hi : i < N) :
    ((accepted L N).filter fun w => (value L w).val = i).card = 1 := by
  let j : Fin (2^L) := ⟨i, hi.trans_le fits⟩
  apply Finset.card_eq_one_iff_existsUnique.mpr
  refine ⟨(value L).symm j, ?_, ?_⟩
  · simp [accepted, j, hi]
  · intro w hw
    apply (value L).injective
    rw [Equiv.apply_symm_apply]
    exact Fin.ext (Finset.mem_filter.mp hw).2

theorem accepted_card (L N : ℕ) (fits : N ≤ 2^L) :
    (accepted L N).card = N := by
  have maps : (↑(accepted L N) : Set (Fin L → Bool)).MapsTo
      (fun w => (value L w).val) (Finset.range N) :=
    fun _ hw => Finset.mem_range.mpr (Finset.mem_filter.mp hw).2
  rw [Finset.card_eq_sum_card_fiberwise maps]
  calc
    _ = ∑ _i ∈ Finset.range N, 1 :=
      Finset.sum_congr rfl fun i hi => oneWord L N i fits (Finset.mem_range.mp hi)
    _ = N := by simp

/-- Use one more than the integer base-two logarithm, including for powers of two. -/
def width (N : ℕ) := N.log2 + 1

theorem widthBounds (N : ℕ) (pos : 0 < N) :
    N ≤ 2^(width N) ∧ 2^(width N) ≤ 2*N := by
  refine ⟨Nat.lt_log2_self.le, ?_⟩
  rw [width, pow_succ']
  exact Nat.mul_le_mul_left 2 (Nat.log2_self_le pos.ne')

theorem width61 : width (2^61 - 2) = 61 := by decide +kernel

/-- Two of the 61-bit strings fall outside the raw list. -/
theorem accepted61 : (accepted 61 (2^61 - 2)).card = 2^61 - 2 ∧
    2^61 - (accepted 61 (2^61 - 2)).card = 2 := by
  rw [accepted_card _ _ (Nat.sub_le _ _)]
  decide

end SetupBits

#print axioms SetupBits.value_eq
#print axioms SetupBits.oneWord
#print axioms SetupBits.accepted_card
#print axioms SetupBits.widthBounds
#print axioms SetupBits.width61
#print axioms SetupBits.accepted61
