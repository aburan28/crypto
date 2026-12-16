import Cubics
import Mathlib.NumberTheory.LucasLehmer
import Mathlib.Order.Interval.Finset.Nat

noncomputable section
namespace LiftMean.Fixture

abbrev p : ℕ := 2^61 - 1

theorem prime : p.Prime := by
  apply lucas_lehmer_sufficiency 61 (by decide)
  norm_num

scoped instance primeFact : Fact p.Prime := ⟨prime⟩

/-- Nonzero integer labels below the seventh-root cutoff 421. -/
def labels : Finset (ZMod p) :=
  (Finset.Icc 1 420).image (fun i : ℕ => (i : ZMod p))

private theorem recover {i : ℕ} (hi : i ∈ Finset.Icc 1 420) :
    (i : ZMod p).val = i :=
  ZMod.val_natCast_of_lt (lt_of_le_of_lt (Finset.mem_Icc.mp hi).2 (by decide : 420 < p))

theorem width : labels.card = 420 := by
  rw [labels, Finset.card_image_of_injOn, Nat.card_Icc]
  intro i hi j hj heq
  exact (recover hi).symm.trans ((congrArg ZMod.val heq).trans (recover hj))

theorem noZero : ∀ t ∈ labels, t ≠ 0 := by
  intro t ht
  obtain ⟨i, hi, rfl⟩ := Finset.mem_image.mp ht
  intro hz
  have h := recover hi
  rw [hz, ZMod.val_zero] at h
  have := (Finset.mem_Icc.mp hi).1
  omega

end LiftMean.Fixture

#print axioms LiftMean.Fixture.prime
#print axioms LiftMean.Fixture.width
#print axioms LiftMean.Fixture.noZero
