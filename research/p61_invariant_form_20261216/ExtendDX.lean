import SeparableRoots
import Mathlib.Algebra.Polynomial.Derivation
import Mathlib.RingTheory.Etale.Kaehler

namespace InvariantForm
open Polynomial KaehlerDifferential

/-- Transport the polynomial derivation with derivative one on the parameter
through the base change isomorphism for a formally étale extension. -/
theorem parameter {F K : Type} [Field F] [Field K] [Algebra F K] [Algebra F[X] K]
    [IsScalarTower F F[X] K] [Algebra.FormallyEtale F[X] K] :
    ∃ D : Derivation F K K, D (algebraMap F[X] K X) = 1 := by
  let dx := (mkDerivation F (1 : K)).liftKaehlerDifferential.liftBaseChange K
  let e := tensorKaehlerEquivOfFormallyEtale F F[X] K
  refine ⟨(dx ∘ₗ e.symm.toLinearMap).compDer (D F K), ?_⟩
  change dx (e.symm (D F K (algebraMap F[X] K X))) = 1
  rw [tensorKaehlerEquivOfFormallyEtale_symm_D_algebraMap]
  rw [LinearMap.liftBaseChange_tmul, one_smul, Derivation.liftKaehlerDifferential_comp_D,
    mkDerivation_X]

end InvariantForm

#print axioms InvariantForm.parameter
