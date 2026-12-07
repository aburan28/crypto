import ECDLPSetupExponentSubexponential
import ECDLPScheduledSimulationCost
namespace Factoring.Aux.Copied.PLib
 theorem steps_wrapDec_le_size (s : Cmd) (xs : List Bool) :
    steps (wrapDec s) xs ≤ (12*sizeOf s+135)*(xs.length+sizeOf s+srcCost s xs+1)^2 := by
  have hv := Cmd.nvars_le_sizeOf s
  have ha := Cmd.narrs_le_sizeOf s
  have hk := Cmd.kmax_le_sizeOf s
  have h := (steps_wrapDec_le s xs).trans sq_bound
  have hcoef : preK (layOf s 0)+costK (layOf s 0)+7 ≤ 12*sizeOf s+135 := by
    simp only [preK, costK, layOf]
    omega
  exact h.trans (Nat.mul_le_mul hcoef (Nat.pow_le_pow_left (by omega) 2))
end Factoring.Aux.Copied.PLib
namespace TensorBoundaryBounds
open Factoring.Aux.Copied Factoring.Aux.Copied.PLib
 theorem setup_exponent_wrapDec_value (r : Nat) (xs : List Bool) (hr : r ≤ xs.length) :
    (Program.run (wrapDec (setupExponentCaller r xs.length)) (startingMemory xs)).1 0 =
      ProductionExplicitExponent r xs.length := by
  rw [run_wrapDec]
  exact (setup_exponent_caller_spec xs.length r (St.init xs) hr rfl).1
end TensorBoundaryBounds
