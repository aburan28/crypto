import Mathlib.Data.ZMod.Basic

namespace IntervalTarget

/-- Cast the consecutive nonzero labels 1 through h to the prime field. -/
def interval (p h : ℕ) [Fact p.Prime] : Finset (ZMod p) :=
  (Finset.range h).image fun i => ((i + 1 : ℕ) : ZMod p)

variable {p h : ℕ} [Fact p.Prime]

private theorem value (gap : h^7 ≤ p-1) (i : ℕ) (hi : i ∈ Finset.range h) :
    ((i + 1 : ℕ) : ZMod p).val = i + 1 := by
  have lower := Nat.le_self_pow (by decide : 7 ≠ 0) h
  have pos := (Fact.out : p.Prime).pos
  rw [Finset.mem_range] at hi
  exact ZMod.val_natCast_of_lt (by omega)

theorem intervalCard (gap : h^7 ≤ p-1) : (interval p h).card = h := by
  unfold interval
  rw [Finset.card_image_of_injOn, Finset.card_range]
  intro i hi j hj ht
  have eq := congrArg ZMod.val ht
  rw [value gap i hi, value gap j hj] at eq
  exact Nat.succ.inj eq

theorem intervalMem (gap : h^7 ≤ p-1) (t : ZMod p) :
    t ∈ interval p h ↔ 0 < t.val ∧ t.val < h+1 := by
  rw [interval, Finset.mem_image]
  constructor
  · rintro ⟨i, hi, rfl⟩
    rw [value gap i hi]
    exact ⟨Nat.succ_pos _, Nat.succ_lt_succ (Finset.mem_range.mp hi)⟩
  · rintro ⟨pos, upper⟩
    refine ⟨t.val - 1, Finset.mem_range.mpr (by omega), ?_⟩
    rw [Nat.sub_add_cancel pos, ZMod.natCast_zmod_val]

theorem p61Range : (420 : ℕ)^7 ≤ (2^61-1)-1 ∧ (2:ℕ)^61-1 < (420+1)^7 := by decide

theorem toyRange : (2 : ℕ)^7 ≤ 503-1 ∧ (503:ℕ) < (2+1)^7 := by decide

end IntervalTarget

#print axioms IntervalTarget.intervalCard
#print axioms IntervalTarget.intervalMem
#print axioms IntervalTarget.p61Range
#print axioms IntervalTarget.toyRange
