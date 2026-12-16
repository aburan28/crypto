import ProjectedCount
import Mathlib.NumberTheory.LucasLehmer

namespace SignedExtension.P61

abbrev p : ℕ := 2305843009213693951

/-- A Lucas–Lehmer certificate for the prime field of the P-61 test curve. -/
theorem prime : Nat.Prime p :=
  lucas_lehmer_sufficiency 61 (by decide) (by norm_num)

instance : Fact p.Prime := ⟨prime⟩

abbrev A : ZMod p := -3
abbrev B : ZMod p := 0x54aa66b458b77ec

instance elliptic : (LiftMean.primary A B).IsElliptic := by
  constructor
  apply isUnit_iff_ne_zero.mpr
  decide

end SignedExtension.P61
#print axioms SignedExtension.P61.prime
#print axioms SignedExtension.P61.elliptic
