import MachinePrimeModularGates

/-!
Compiled chord arithmetic contracts. These are generic upstream candidates.
The point endpoint covers active, finite, distinct-X inputs; cost contracts count
the existing list-backed evaluator, not construction or bit-level execution.
See PRODUCTION_EXPONENT_PROOF_MAP_20261202.md in the parent study.
-/

namespace TensorBoundaryBounds.PrimeModularGates

theorem modSubWord_value {width N : ℕ} [NeZero N] (x y : Word width)
    (hc : 2*N ≤ 2^width) (hx : wordNat x < N) (hy : wordNat y < N) :
    wordValueMod N (modSubWord N x y).value = wordValueMod N x-wordValueMod N y := by
  unfold wordValueMod
  rw [modSubWord_nat x y (NeZero.pos N) hc hx hy,ZMod.natCast_mod]
  simp [Nat.cast_sub hy.le,sub_eq_add_neg]

theorem modSubWord_reduced {width N : ℕ} (x y : Word width)
    (hN : 0 < N) (hc : 2*N ≤ 2^width) (hx : wordNat x < N) (hy : wordNat y < N) :
    wordNat (modSubWord N x y).value < N := by
  rw [modSubWord_nat x y hN hc hx hy]
  exact Nat.mod_lt _ hN

end TensorBoundaryBounds.PrimeModularGates
