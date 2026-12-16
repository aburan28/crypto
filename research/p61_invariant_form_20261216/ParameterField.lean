import ExtendDX
import Mathlib.RingTheory.Etale.Field

noncomputable section
namespace InvariantForm
open LabelRadicals IntervalTarget Polynomial

variable {p h : ℕ} [Fact p.Prime] {A B : ZMod p} (c : Inputs h A B)
    (y : (interval p h) → Generic p)
    (sq : ∀ t, y t ^ 2 = algebraMap (ZMod p)[X] (Generic p) (rad A B t.val))

instance parameterTower : IsScalarTower (ZMod p) (ZMod p)[X] (radicalField y) :=
  IsScalarTower.to₁₂₄ (ZMod p) (ZMod p)[X] (FractionRing (ZMod p)[X]) (radicalField y)

/-- Regard each root as an element of the generated field. -/
def localY (t : interval p h) : radicalField y :=
  ⟨y t, IntermediateField.mem_adjoin_of_mem _ (Set.mem_range_self t)⟩

include sq in
theorem localSq (t : interval p h) :
    (localY y t)^2 = algebraMap (ZMod p)[X] (radicalField y) (rad A B t.val) := by
  apply Subtype.ext
  exact sq t

theorem baseInj : Function.Injective (algebraMap (ZMod p)[X] (radicalField y)) := by
  intro a b e
  exact faithfulBase p (congrArg Subtype.val e)

include c sq in
/-- Localization and separability make the generated field formally étale over
the polynomial ring, so its parameter has derivative one for some derivation. -/
theorem derivativeExists :
    ∃ D : Derivation (ZMod p) (radicalField y) (radicalField y),
      D (algebraMap (ZMod p)[X] (radicalField y) X) = 1 := by
  let L := FractionRing (ZMod p)[X]
  have : Algebra.FormallyEtale (ZMod p)[X] L :=
    Algebra.FormallyEtale.of_isLocalization (nonZeroDivisors (ZMod p)[X])
  have : Algebra.IsSeparable L (radicalField y) := fieldSeparable c y sq
  have : Algebra.FormallyEtale L (radicalField y) :=
    Algebra.FormallyEtale.of_isSeparable _ _
  have := Algebra.FormallyEtale.comp (ZMod p)[X] L (radicalField y)
  exact parameter

end InvariantForm

#print axioms InvariantForm.parameterTower
#print axioms InvariantForm.localSq
#print axioms InvariantForm.baseInj
#print axioms InvariantForm.derivativeExists
