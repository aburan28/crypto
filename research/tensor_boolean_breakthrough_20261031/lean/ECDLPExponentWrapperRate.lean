import ECDLPSetupExponentResources
import ECDLPExponentScalarWrapper
namespace TensorBoundaryBounds
open Factoring.Aux Ex Uni UCost ECDLP.L65 ECDLP.L72
open Factoring.Aux.Copied.PLib
theorem setupExponentCaller_size_subexponential (k : Nat) (hk : 1 ≤ k) :
    ∃ A : Nat, ∀ n r, r ≤ n → sizeOf (setupExponentCaller r n) ≤ A*2^(n/k) := by
  let c := sizeOf (cset sE 11)+sizeOf (cset ellE 307)+sizeOf (cset (kbE 307) 43)+
      sizeOf (Cmd.copy 316 43)+sizeOf (topSet 43)+5
  let d := sizeOf log2E
  let W (n : Nat) := ((10000000*(n+1))+10000)
  let J (n : Nat) := (3*((48+(10*n))^8))
  let R (n : Nat) := ((((J n)+(30*n))+(2*(380+(66*(n+1)))))+50014)
  let E (n : Nat) := (((((((10*n)+1)*7000)*(((R n)+1)^4))+(300000000*(n+1)))+(30*d))+30400)
  let B (n : Nat) := (((c+((1000*(W n))*(1001+(9*(W n)))))+((1000*(E n))*((914+(3*n))+(9*(E n)))))+1)
  have hW : AlongScheduleSubexponential (fun _ n => W n) id := by
    unfold W
    exact (PrimeHowellBitCost.alongScheduleSubexponential_add (alongScheduleSubexponential_mul (alongScheduleSubexponential_const 10000000 id) (PrimeHowellBitCost.alongScheduleSubexponential_add (alongScheduleSubexponential_input id) (alongScheduleSubexponential_const 1 id))) (alongScheduleSubexponential_const 10000 id))
  have hJ : AlongScheduleSubexponential (fun _ n => J n) id := by
    unfold J
    exact (alongScheduleSubexponential_mul (alongScheduleSubexponential_const 3 id) (alongScheduleSubexponential_pow (PrimeHowellBitCost.alongScheduleSubexponential_add (alongScheduleSubexponential_const 48 id) (alongScheduleSubexponential_mul (alongScheduleSubexponential_const 10 id) (alongScheduleSubexponential_input id))) 8))
  have hR : AlongScheduleSubexponential (fun _ n => R n) id := by
    unfold R
    exact (PrimeHowellBitCost.alongScheduleSubexponential_add (PrimeHowellBitCost.alongScheduleSubexponential_add (PrimeHowellBitCost.alongScheduleSubexponential_add hJ (alongScheduleSubexponential_mul (alongScheduleSubexponential_const 30 id) (alongScheduleSubexponential_input id))) (alongScheduleSubexponential_mul (alongScheduleSubexponential_const 2 id) (PrimeHowellBitCost.alongScheduleSubexponential_add (alongScheduleSubexponential_const 380 id) (alongScheduleSubexponential_mul (alongScheduleSubexponential_const 66 id) (PrimeHowellBitCost.alongScheduleSubexponential_add (alongScheduleSubexponential_input id) (alongScheduleSubexponential_const 1 id)))))) (alongScheduleSubexponential_const 50014 id))
  have hE : AlongScheduleSubexponential (fun _ n => E n) id := by
    unfold E
    exact (PrimeHowellBitCost.alongScheduleSubexponential_add (PrimeHowellBitCost.alongScheduleSubexponential_add (PrimeHowellBitCost.alongScheduleSubexponential_add (alongScheduleSubexponential_mul (alongScheduleSubexponential_mul (PrimeHowellBitCost.alongScheduleSubexponential_add (alongScheduleSubexponential_mul (alongScheduleSubexponential_const 10 id) (alongScheduleSubexponential_input id)) (alongScheduleSubexponential_const 1 id)) (alongScheduleSubexponential_const 7000 id)) (alongScheduleSubexponential_pow (PrimeHowellBitCost.alongScheduleSubexponential_add hR (alongScheduleSubexponential_const 1 id)) 4)) (alongScheduleSubexponential_mul (alongScheduleSubexponential_const 300000000 id) (PrimeHowellBitCost.alongScheduleSubexponential_add (alongScheduleSubexponential_input id) (alongScheduleSubexponential_const 1 id)))) (alongScheduleSubexponential_mul (alongScheduleSubexponential_const 30 id) (alongScheduleSubexponential_const d id))) (alongScheduleSubexponential_const 30400 id))
  have hB : AlongScheduleSubexponential (fun _ n => B n) id := by
    unfold B
    exact (PrimeHowellBitCost.alongScheduleSubexponential_add (PrimeHowellBitCost.alongScheduleSubexponential_add (PrimeHowellBitCost.alongScheduleSubexponential_add (alongScheduleSubexponential_const c id) (alongScheduleSubexponential_mul (alongScheduleSubexponential_mul (alongScheduleSubexponential_const 1000 id) hW) (PrimeHowellBitCost.alongScheduleSubexponential_add (alongScheduleSubexponential_const 1001 id) (alongScheduleSubexponential_mul (alongScheduleSubexponential_const 9 id) hW)))) (alongScheduleSubexponential_mul (alongScheduleSubexponential_mul (alongScheduleSubexponential_const 1000 id) hE) (PrimeHowellBitCost.alongScheduleSubexponential_add (PrimeHowellBitCost.alongScheduleSubexponential_add (alongScheduleSubexponential_const 914 id) (alongScheduleSubexponential_mul (alongScheduleSubexponential_const 3 id) (alongScheduleSubexponential_input id))) (alongScheduleSubexponential_mul (alongScheduleSubexponential_const 9 id) hE)))) (alongScheduleSubexponential_const 1 id))
  obtain ⟨A, hA⟩ := hB k hk
  refine ⟨A, fun n r hr => ?_⟩
  have hb : sizeOf (setupExponentCaller r n) ≤ B n := setupExponentCaller_size_uniform n r hr
  exact hb.trans (hA n)
end TensorBoundaryBounds

namespace TensorBoundaryBounds
open Factoring.Aux Ex Factoring.Aux.Copied Factoring.Aux.Copied.PLib
theorem setup_exponent_wrapDec_subexponential (k : Nat) (hk : 1 ≤ k) :
    ∃ C : Nat, ∀ (r : Nat) (xs : List Bool), r ≤ xs.length →
      (Program.run (wrapDec (setupExponentCaller r xs.length)) (startingMemory xs)).1 0 =
        ProductionExplicitExponent r xs.length ∧
      steps (wrapDec (setupExponentCaller r xs.length)) xs ≤ C*2^(xs.length/k) := by
  have hk3 : 1 ≤ 3*k := by omega
  obtain ⟨A, hA⟩ := setupExponentCaller_size_subexponential (3*k) hk3
  obtain ⟨B, hB⟩ := alongScheduleSubexponential_input id (3*k) hk3
  obtain ⟨D, hD⟩ := setup_exponent_caller_subexponential (3*k) hk3
  refine ⟨(12*A+135)*(B+A+D+1)^2, fun r xs hr => ?_⟩
  refine ⟨setup_exponent_wrapDec_value r xs hr, ?_⟩
  let s := setupExponentCaller r xs.length
  let E := 2^(xs.length/(3*k))
  have hsize : sizeOf s ≤ A*E := hA xs.length r hr
  have hlen : xs.length ≤ B*E := hB xs.length
  have hsrc : srcCost s xs ≤ D*E :=
    (hD xs.length r (St.init xs) hr rfl).2.2
  have hE : 1 ≤ E := Nat.one_le_two_pow
  have hcoef : 12*sizeOf s+135 ≤ (12*A+135)*E := by
    nlinarith only [hsize, hE]
  have hsum : xs.length+sizeOf s+srcCost s xs+1 ≤ (B+A+D+1)*E := by
    nlinarith only [hlen, hsize, hsrc, hE]
  have hpow : E^3 ≤ 2^(xs.length/k) := by
    dsimp only [E]
    rw [← pow_mul]
    apply Nat.pow_le_pow_right (by decide)
    simpa only [Nat.mul_comm] using Factoring.Aux.mul_div_mul_le 3 k xs.length
  calc
    _ ≤ (12*sizeOf s+135)*(xs.length+sizeOf s+srcCost s xs+1)^2 :=
      steps_wrapDec_le_size s xs
    _ ≤ ((12*A+135)*E)*((B+A+D+1)*E)^2 :=
      Nat.mul_le_mul hcoef (Nat.pow_le_pow_left hsum 2)
    _ = ((12*A+135)*(B+A+D+1)^2)*E^3 := by ring
    _ ≤ _ := Nat.mul_le_mul_left _ hpow
end TensorBoundaryBounds
