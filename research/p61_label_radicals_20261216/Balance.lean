import LocalInput

namespace LabelRadicals

variable {I L : Type} [Fintype I] [DecidableEq L] (label : I → L) (sign : I → Bool)

/-- The signed multiplicity of a label, counting each position separately. -/
def net (t : L) : ℤ :=
  ((Finset.univ.filter fun i => label i = t ∧ sign i = true).card : ℤ) -
  ((Finset.univ.filter fun i => label i = t ∧ sign i = false).card : ℤ)

theorem netSmall (t : L) : |net label sign t| ≤ (Fintype.card I : ℤ) := by
  have bound (b : Bool) := Finset.card_le_univ
    (Finset.univ.filter fun i => label i = t ∧ sign i = b)
  have hp := bound true
  have hn := bound false
  rw [net, abs_le]
  omega

/-- Within each label, a bijection between the two sign fibers pairs
the original positions, including repeated occurrences of either sign. -/
theorem matchSigns (h : ∀ t, net label sign t = 0) :
    ∃ τ : I → I, Function.Involutive τ ∧ (∀ i, τ i ≠ i) ∧
      ∀ i, label (τ i) = label i ∧ sign (τ i) = (!sign i) := by
  let fiber (t : L) (b : Bool) := {i : I // label i = t ∧ sign i = b}
  let pair (t : L) : fiber t true ≃ fiber t false :=
    Fintype.equivOfCardEq (by
      dsimp only [fiber]
      rw [Fintype.card_subtype, Fintype.card_subtype]
      exact_mod_cast sub_eq_zero.mp (h t))
  let flip (t : L) (b : Bool) : fiber t b ≃ fiber t (!b) :=
    match b with
    | true => pair t
    | false => (pair t).symm
  let τ (i : I) := (flip (label i) (sign i) ⟨i, rfl, rfl⟩).val
  have step (t : L) (b : Bool) (i : fiber t b) : τ i.val = (flip t b i).val := by
    rcases i with ⟨i, rfl, rfl⟩
    rfl
  have twice (t : L) (b : Bool) (i : fiber t b) : τ (τ i.val) = i.val := by
    rw [step t b i, step t _ (flip t b i)]
    cases b with
    | false => exact congrArg Subtype.val ((pair t).apply_symm_apply i)
    | true => exact congrArg Subtype.val ((pair t).symm_apply_apply i)
  have spec (i : I) : label (τ i) = label i ∧ sign (τ i) = (!sign i) :=
    (flip (label i) (sign i) ⟨i, rfl, rfl⟩).property
  refine ⟨τ, fun i => twice (label i) (sign i) ⟨i, rfl, rfl⟩, ?_, spec⟩
  intro i eq
  have contra := (spec i).2
  rw [eq] at contra
  cases e : sign i <;> simp [e] at contra

end LabelRadicals
#print axioms LabelRadicals.netSmall
#print axioms LabelRadicals.matchSigns
