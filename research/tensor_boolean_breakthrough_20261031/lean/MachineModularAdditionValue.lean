import MachinePrimeModularGates

/-! Compiled finite nonvertical doubling contracts. Generic upstream candidates.
Costs concern the existing list evaluator; infinity and vertical cases remain open. -/

namespace TensorBoundaryBounds.PrimeModularGates

theorem modAddWord_field {width N : ℕ} [NeZero N] (x y : Word width)
    (hc : 2*N ≤ 2^width) (hx : wordNat x < N) (hy : wordNat y < N) :
    wordValueMod N (modAddWord N x y).value = wordValueMod N x + wordValueMod N y := by
  change (wordNat (modAddWord N x y).value : ZMod N) = _
  rw [modAddWord_nat x y (NeZero.pos N) hc hx hy, ZMod.natCast_mod, Nat.cast_add]
  rfl

end TensorBoundaryBounds.PrimeModularGates
