import MachineRuntimeL76Eng
import MachineRuntimeL76Merge
import ECDLP.L104_Final

noncomputable section
namespace ECDLP.L104R
open Finset Factoring.Aux Ex ECDLP.L65 ECDLP.L70 ECDLP.L80 ECDLP.L96
  ECDLP.L92 ECDLP.L104 ECDLP.L61 ECDLP

theorem runtime_subexp_ge2 (r : ℕ) (hr1 : 1 ≤ r) :
    ECDLP.SubexponentialRateStmt (r + 1) := by
  have C := edgeCoreFL_real2 r
  have hPfr : ∀ (x : Inst) (τ : List Bool), Good (r + 1) x τ →
      T1 r ≤ (redInp x τ).len → ∀ s, FrameIn r (redInp x τ) s →
      PL r (redInp x τ).len s.ar :=
    fun x τ hG hT s hF => pl_of_frame r x τ hG hT s hF
  have hnet := edgeNetValueF_of_core r hr1 (edgeCoreFL_real2 r)
    (ECDLP.L96.realRep_real2 r) hPfr
  exact runtime_subexponentialRate_engF r
    (engFullH r (Ereal2 r) (gEreal2 r) (btReal2 r)) 1400 1 10
    le_rfl le_rfl (by norm_num) le_rfl
    (engFullHF_val r (PL_cong r) (PL_norm r) (edgeCoreFL_real2 r) hnet hPfr)
    (engFullHF_cost r (PL_cong r) (PL_norm r) (edgeCoreFL_real2 r) hPfr)

theorem runtime_subexponentialRate_one : ECDLP.SubexponentialRateStmt 1 :=
  ECDLP.L92.runtime_subexponentialRate_eng_L35 0 ECDLP.L102.eng1
    1400 1 10 le_rfl le_rfl (by norm_num) le_rfl
    ECDLP.L102.engVal_one ECDLP.L102.engCost_one

/-- Unconditional subexponential-rate statement whose positive-arity oracle uses
the runtime checker rather than the arity-unrolled `checkC`. -/
theorem runtime_subexponentialRate_all :
    ∀ m : ℕ, ECDLP.SubexponentialRateStmt m := by
  intro m
  match m with
  | 0 => exact ECDLP.L77.subexponentialRate_zero_enc
  | 1 => exact runtime_subexponentialRate_one
  | r + 2 => exact runtime_subexp_ge2 (r + 1) (by omega)


end ECDLP.L104R
end
