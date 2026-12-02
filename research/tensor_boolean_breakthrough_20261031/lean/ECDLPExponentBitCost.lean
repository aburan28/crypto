import ECDLPExponentWrapperRate
/-! Cost of the literal fullP scalar wrapper. Its outOf convention is not binary serialization of the exponent; command construction is excluded. -/
namespace Factoring.Aux.Copied.PLib
theorem lits_wrapDec_le_size (s : Cmd) :
    Sim.lits (wrapDec s) ≤ 20+6*sizeOf s+(sizeOf s+2)*sizeOf s := by
  have hp := lits_pro_le (layOf s 0)
  have hc := lits_compile_le (layOf s 0) s
  have hv := Cmd.nvars_le_sizeOf s
  have ha := Cmd.narrs_le_sizeOf s
  simp only [layOf] at hp hc
  simp only [wrapDec, Sim.lits, max_le_iff, layOf]
  constructor
  · nlinarith
  · constructor
    · nlinarith
    · omega
end Factoring.Aux.Copied.PLib

namespace TensorBoundaryBounds
open Factoring.Aux Ex Factoring.Aux.Copied Factoring.Aux.Copied.PLib
theorem setup_exponent_fullP_cost_subexponential (k : Nat) (hk : 1 ≤ k) :
    ∃ C : Nat, ∀ (r : Nat) (xs : List Bool), r ≤ xs.length →
      (Sim.fullP (wrapDec (setupExponentCaller r xs.length))).cost
        (SProg.initStacks xs) ≤ C*2^(xs.length/k) := by
  have hk5 : 1 ≤ 5*k := by omega
  obtain ⟨A, hA⟩ := setupExponentCaller_size_subexponential (5*k) hk5
  obtain ⟨B, hB⟩ := alongScheduleSubexponential_input id (5*k) hk5
  obtain ⟨T, hT⟩ := setup_exponent_wrapDec_subexponential (5*k) hk5
  refine ⟨2000*(21+8*A+A^2)*(T+B+1)^3, fun r xs hr => ?_⟩
  let s := setupExponentCaller r xs.length
  let E := 2^(xs.length/(5*k))
  have hsize : sizeOf s ≤ A*E := hA xs.length r hr
  have hlen : xs.length ≤ B*E := hB xs.length
  have hsteps : steps (wrapDec s) xs ≤ T*E := (hT r xs hr).2
  have hE : 1 ≤ E := Nat.one_le_two_pow
  have hE2 : E ≤ E^2 := Nat.le_self_pow (by decide) _
  have hsize2 : (sizeOf s)^2 ≤ A^2*E^2 := by
    calc
      _ ≤ (A*E)^2 := Nat.pow_le_pow_left hsize 2
      _ = _ := by ring
  have hsizeE2 : sizeOf s ≤ A*E^2 := hsize.trans (Nat.mul_le_mul_left A hE2)
  have hlits : Sim.lits (wrapDec s)+1 ≤ (21+8*A+A^2)*E^2 := by
    have h := lits_wrapDec_le_size s
    nlinarith only [h, hsize2, hsizeE2, hE, hE2]
  have hsum : steps (wrapDec s) xs+xs.length+1 ≤ (T+B+1)*E := by
    nlinarith only [hsteps, hlen, hE]
  have hpow : E^5 ≤ 2^(xs.length/k) := by
    dsimp only [E]
    rw [← pow_mul]
    apply Nat.pow_le_pow_right (by decide)
    simpa only [Nat.mul_comm] using Factoring.Aux.mul_div_mul_le 5 k xs.length
  calc
    _ ≤ 2000*(Sim.lits (wrapDec s)+1)*(steps (wrapDec s) xs+xs.length+1)^3 :=
      (Sim.fullP_spec (wrapDec s) xs).2
    _ ≤ (2000*((21+8*A+A^2)*E^2))*((T+B+1)*E)^3 :=
      Nat.mul_le_mul (Nat.mul_le_mul_left 2000 hlits) (Nat.pow_le_pow_left hsum 3)
    _ = (2000*(21+8*A+A^2)*(T+B+1)^3)*E^5 := by ring
    _ ≤ _ := Nat.mul_le_mul_left _ hpow
end TensorBoundaryBounds
