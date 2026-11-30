import Mathlib.GroupTheory.Perm.Cycle.Type
import Mathlib.Data.ZMod.Basic

/-!
# H116 return-phase obstruction endpoints

Mathlib already classifies conjugacy in a finite symmetric group by cycle type.
This module applies that theorem as stated and records the one generic bridge
needed to lift a conjugating permutation through a surjective affine action.
It does not assert that a concrete affine action is surjective, and it makes no
ECDLP or complexity claim.
-/

namespace H116ReturnPhase

variable {α G : Type*} [Fintype α] [DecidableEq α]

/-- Cycle type is already a complete conjugacy invariant for a return map on a
finite fiber.  This is a direct endpoint of Mathlib's classification theorem. -/
theorem cycleType_complete_for_returnPhase (σ τ : Equiv.Perm α) :
    IsConj σ τ ↔ σ.cycleType = τ.cycleType :=
  Equiv.Perm.isConj_iff_cycleType_eq

/-- If an affine action realizes every permutation of the finite fiber, then
equal cycle types admit a conjugator inside the acting group. -/
theorem returnPhase_conjugator_lifts [Group G]
    (ρ : G →* Equiv.Perm α) (hρ : Function.Surjective ρ) (g h : G)
    (hcycle : (ρ g).cycleType = (ρ h).cycleType) :
    ∃ k : G, ρ k * ρ g * (ρ k)⁻¹ = ρ h := by
  have hconj : IsConj (ρ g) (ρ h) :=
    Equiv.Perm.isConj_iff_cycleType_eq.mpr hcycle
  obtain ⟨π, hπ⟩ := isConj_iff.mp hconj
  obtain ⟨k, rfl⟩ := hρ π
  exact ⟨k, hπ⟩

/-- The common mod-two linear part of census classes 3, 6, and 9. -/
def orderThreeLinear (v : Fin 2 → ZMod 2) : Fin 2 → ZMod 2
  | 0 => v 1
  | 1 => v 0 + v 1

/-- The order-three linear part in the first census collision fixes only the
zero two-torsion vector.  Hence it cannot be the reduction of Frobenius on a
marked model whose nonzero two-torsion point is rational. -/
theorem orderThreeLinear_fixed_eq_zero (v : Fin 2 → ZMod 2)
    (hfixed : orderThreeLinear v = v) : v = 0 := by
  revert v
  decide

/-- Contrapositive form used by the rational-two-torsion compatibility screen. -/
theorem orderThreeLinear_no_nonzero_fixed (v : Fin 2 → ZMod 2) (hv : v ≠ 0) :
    orderThreeLinear v ≠ v := by
  intro hfixed
  exact hv (orderThreeLinear_fixed_eq_zero v hfixed)

end H116ReturnPhase

#print axioms H116ReturnPhase.cycleType_complete_for_returnPhase
#print axioms H116ReturnPhase.returnPhase_conjugator_lifts
#print axioms H116ReturnPhase.orderThreeLinear_fixed_eq_zero
#print axioms H116ReturnPhase.orderThreeLinear_no_nonzero_fixed
