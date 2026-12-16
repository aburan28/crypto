import Words
import Mathlib.Data.Fin.Tuple.Basic
import Mathlib.Algebra.BigOperators.Group.Finset.Sigma

noncomputable section
namespace WordEnergy

/-- The second letter avoids both signs of the first. Later positions allow
two exclusions plus one for each earlier position. -/
def budget (k : ℕ) : ℕ := if k = 0 then 0 else if k = 1 then 2 else k + 2

def J (f : ℕ) := f * (f-2) * (f-4) * (f-5) * (f-6) * (f-7) * (f-8)

variable {α : Type*}

/-- Appending preserves the distinction between all allowed prefix-letter pairs. -/
private def extend (k : ℕ) : (Σ _ : Word α k, α) ↪ Word α (k+1) where
  toFun z := Fin.snoc (α := fun _ => α) z.1 z.2
  inj' := by
    rintro ⟨p,a⟩ ⟨q,b⟩ h
    obtain ⟨rfl,rfl⟩ := Fin.snoc_injective2 (α := fun _ => α) h
    rfl

variable [Fintype α] [DecidableEq α]

def language (ban : ∀ k, Word α k → Finset α) : ∀ k, Finset (Word α k)
  | 0 => {Fin.elim0}
  | k+1 => ((language ban k).sigma fun w => Finset.univ \ ban k w).map (extend k)

theorem growth (ban : ∀ k, Word α k → Finset α) (k : ℕ)
    (cap : ∀ w ∈ language ban k, (ban k w).card ≤ budget k) :
    (language ban k).card * (Fintype.card α - budget k) ≤ (language ban (k+1)).card := by
  rw [language, Finset.card_map, Finset.card_sigma]
  calc
    _ = ∑ _w ∈ language ban k, (Fintype.card α - budget k) := by
      rw [Finset.sum_const, nsmul_eq_mul, Nat.cast_id]
    _ ≤ _ := Finset.sum_le_sum fun w hw => by
      rw [Finset.card_sdiff_of_subset (Finset.subset_univ _), Finset.card_univ]
      exact Nat.sub_le_sub_left (cap w hw) _

theorem seven (ban : ∀ k, Word α k → Finset α)
    (cap : ∀ k < 7, ∀ w ∈ language ban k, (ban k w).card ≤ budget k) :
    J (Fintype.card α) ≤ (language ban 7).card := by
  have step (k : ℕ) (hk : k < 7) := growth ban k (cap k hk)
  have base := step 0 (by decide)
  rw [language, Finset.card_singleton, Nat.one_mul, show budget 0 = 0 by rfl,
    Nat.sub_zero] at base
  unfold J
  refine (Nat.mul_le_mul_right _ ?_).trans (step 6 (by decide))
  refine (Nat.mul_le_mul_right _ ?_).trans (step 5 (by decide))
  refine (Nat.mul_le_mul_right _ ?_).trans (step 4 (by decide))
  refine (Nat.mul_le_mul_right _ ?_).trans (step 3 (by decide))
  refine (Nat.mul_le_mul_right _ ?_).trans (step 2 (by decide))
  exact (Nat.mul_le_mul_right _ base).trans (step 1 (by decide))

theorem language_clean (ban : ∀ k, Word α k → Finset α) (opp : α → α)
    (inv : Function.Involutive opp) (free : ∀ a, opp a ≠ a) {n : ℕ}
    (exclude : ∀ k < n, ∀ w ∈ language ban k, ∀ i, opp (w i) ∈ ban k w) :
    ∀ w ∈ language ban n, clean opp w := by
  induction n with
  | zero => exact fun _ _ i => Fin.elim0 i
  | succ k ih =>
    intro w hw
    rw [language] at hw
    obtain ⟨⟨v,a⟩, hp, rfl⟩ := Finset.mem_map.mp hw
    obtain ⟨hv, ha⟩ := Finset.mem_sigma.mp hp
    have prior := ih (fun j hj => exclude j (Nat.lt_succ_of_lt hj)) v hv
    have valid (i : Fin k) : a ≠ opp (v i) := by
      intro e
      exact (Finset.mem_sdiff.mp ha).2 (e.symm ▸ exclude k (Nat.lt_succ_self k) v hv i)
    change clean opp (Fin.snoc (α := fun _ => α) v a)
    intro i j
    cases i using Fin.lastCases <;> cases j using Fin.lastCases <;>
      simp only [Fin.snoc_last, Fin.snoc_castSucc]
    · exact (free a).symm
    · exact valid _
    · rename_i i
      intro e
      exact valid i ((congrArg opp e).trans (inv a)).symm
    · exact prior _ _

end WordEnergy
#print axioms WordEnergy.growth
#print axioms WordEnergy.seven
#print axioms WordEnergy.language_clean
