import EventForm
import Mathlib.RingTheory.Derivation.Basic

namespace LabelRadicals
open Polynomial

/-- The field that witnesses simultaneous roots is deliberately too large
for differentiating with respect to X. This holds even for derivations
taking values in a module of differentials. -/
theorem closureKills (p : ℕ) [Fact p.Prime] {M : Type} [AddCommMonoid M]
    [Module (Generic p) M] [Module (ZMod p) M]
    (D : Derivation (ZMod p) (Generic p) M) (x : Generic p) : D x = 0 := by
  obtain ⟨z, rfl⟩ := IsAlgClosed.exists_pow_nat_eq x (Fact.out : p.Prime).pos
  rw [D.leibniz_pow, ← Nat.cast_smul_eq_nsmul (Generic p), CharP.cast_eq_zero, zero_smul]

theorem noParameterDerivative (p : ℕ) [Fact p.Prime] :
    ¬ ∃ D : Derivation (ZMod p) (Generic p) (Generic p),
      D (algebraMap (ZMod p)[X] (Generic p) X) = 1 := by
  rintro ⟨D, h⟩
  exact zero_ne_one ((closureKills p D _).symm.trans h)

end LabelRadicals
#print axioms LabelRadicals.closureKills
#print axioms LabelRadicals.noParameterDerivative
