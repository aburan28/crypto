import ECDLPChainCompiled
import FactoringAux.UniTopV
import FactoringAux.UniExp
import FactoringAux.UniGlue

namespace Factoring.Aux
open Copied.PLib
/-- Numeric scheduled envelope used by the original five-output loader. -/
theorem topSet_scheduled_envelope :
    ∀ k : Nat, 1 ≤ k → ∃ C : Nat, ∀ n : Nat,
      5*((64*(lvlV (Kb K0u (ellOf n))+1)^3)^5+2)+1 ≤ C*2^(n/k) := by
  obtain ⟨Z, _, _, _, _, _, _, hV, hZ⟩ := uni_exp
  intro k hk
  obtain ⟨C, hC⟩ := hZ (16*k) (by omega)
  let a := 5*64^5+11
  refine ⟨a*2^(15*(C+1)), fun n => ?_⟩
  have hp : ∀ V : Nat, 5*((64*(V+1)^3)^5+2)+1 ≤ a*(V+1)^15 := by
    intro V
    have hone : 1 ≤ (V+1)^15 := Nat.one_le_pow _ _ (by omega)
    have he : 5*((64*(V+1)^3)^5+2)+1 = 5*64^5*(V+1)^15+11 := by ring
    rw [he]
    dsimp only [a]
    nlinarith
  calc
    _ ≤ a*(lvlV (Kb K0u (ellOf n))+1)^15 := hp _
    _ ≤ a*(2^(Z n)+1)^15 := Nat.mul_le_mul_left _
      (Nat.pow_le_pow_left (Nat.add_le_add_right (hV n) 1) 15)
    _ ≤ a*(2^(15*(C+1))*2^(n/k)) := Nat.mul_le_mul_left _
      (pow_absorb 15 k C n (Z n) hk (hC n))
    _ = _ := by rw [Nat.mul_assoc]

/-- Charge all five scheduled parameter outputs using the existing uniform exponent. -/
theorem topSet_scheduled_cost :
    ∀ k : Nat, 1 ≤ k → ∃ C : Nat, ∀ (n q : Nat) (st : St),
      st.sc q = Kb K0u (ellOf n) → (q < 5 ∨ 10 ≤ q) → q < 999 →
      (Cmd.run (topSet q) st).2 ≤ C * 2^(n/k) := by
  intro k hk
  obtain ⟨C, hC⟩ := topSet_scheduled_envelope k hk
  exact ⟨C, fun n q st hK hq hq9 =>
    (topSet_spec st hK hq hq9).2.2.2.2.trans (hC n)⟩

end Factoring.Aux
