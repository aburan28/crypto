import ECDLPCompleteExponentCost
import ECDLPScheduledArithmeticClosure

namespace TensorBoundaryBounds
open Factoring.Aux Ex ECDLP.L60 ECDLP.L65 ECDLP.L72
namespace ExponentCostData
def J (n : Nat) : Nat := 3*(48+10*n)^8
def W (n : Nat) : Nat := 10000000*(n+1)*(40*n+4)*(1+(J n))+20*n*(J n)^4
def M (n : Nat) : Nat := 20*n+40*n*(J n)^4*((W n)+1)+9
def Rf (n : Nat) : Nat := 2000000*(n+1)*(40*n+4)+(J n)+(W n)+2
def Rp (n : Nat) : Nat := (J n)+(M n)+10*n+828*(n+1)*(40*n+4)
def Rz (n : Nat) : Nat := (W n)+(J n)^4+(M n)+10*n+64
def Vf (n : Nat) : Nat := 8*((Rf n)+1)^2
def Vp (n : Nat) : Nat := 512*((Rp n)+1)^2
def Vz (n : Nat) : Nat := 8192*((Rz n)+1)^3
def Vc (n : Nat) : Nat := 14*(W n)+7+((J n)^4+9)*((W n)+(M n)+2*(J n)+65)+(W n)+2*((M n)+48+65)
def Cf (n : Nat) : Nat := (64*((Vf n)+1)^3)^100
def Cp (n : Nat) : Nat := (64*((Vp n)+1)^3)^100
def Cz (n : Nat) : Nat := (64*((Vz n)+1)^3)^100
def Cc (n : Nat) : Nat := (10*n+1)*((64*(8*((J n)+(W n)+(M n))+131)^3)^dp log2E+8000*((J n)+(W n)+(M n)+1)^6+53)
def U (n : Nat) : Nat := 10*n*(2000*((J n)+(W n)+1)^6+7*(W n)+82+((W n)+1)*(4*(J n)^4+6)+4*(10*n)*(J n)^4*((W n)+1))+1
def Rw (n : Nat) : Nat := ((J n)+1)^3+2000000*(n+1)*(40*n+4)+4*(40*n+4)+4
def V (n : Nat) : Nat := 16*n+64+9^40*(48+n)^640
def P (n : Nat) : Nat := 2*(64*(4*(V n)*(V n)+1)^3)^100+1
def Q (n : Nat) : Nat := (64*(48+n+1)^3)^100
def Ww (n : Nat) : Nat := (64*(3*((Rw n)+1)^2+1)^3)^100
end ExponentCostData
def setupExponentArithmeticBound (n : Nat) : Nat := (ExponentCostData.P n)+(ExponentCostData.Q n)+(ExponentCostData.Ww n)+6+(ExponentCostData.U n)+12*(ExponentCostData.M n)+100*n+110+((ExponentCostData.Cf n)+(ExponentCostData.Cp n)+(ExponentCostData.Cc n)+(ExponentCostData.Cz n)+40*((ExponentCostData.Vf n)+(ExponentCostData.Vp n)+(ExponentCostData.Vc n)+(ExponentCostData.Vz n))+312)
theorem setupExponentArithmeticBound_subexponential :
    AlongScheduleSubexponential (fun _ n => setupExponentArithmeticBound n) id := by
  have hJ : AlongScheduleSubexponential (fun _ n => ExponentCostData.J n) id := by
    unfold ExponentCostData.J
    exact (alongScheduleSubexponential_mul (alongScheduleSubexponential_const (3) id) (alongScheduleSubexponential_pow (PrimeHowellBitCost.alongScheduleSubexponential_add (alongScheduleSubexponential_const (48) id) (alongScheduleSubexponential_mul (alongScheduleSubexponential_const (10) id) (alongScheduleSubexponential_input id))) (8)))
  have hW : AlongScheduleSubexponential (fun _ n => ExponentCostData.W n) id := by
    unfold ExponentCostData.W
    exact (PrimeHowellBitCost.alongScheduleSubexponential_add (alongScheduleSubexponential_mul (alongScheduleSubexponential_mul (alongScheduleSubexponential_mul (alongScheduleSubexponential_const (10000000) id) (PrimeHowellBitCost.alongScheduleSubexponential_add (alongScheduleSubexponential_input id) (alongScheduleSubexponential_const (1) id))) (PrimeHowellBitCost.alongScheduleSubexponential_add (alongScheduleSubexponential_mul (alongScheduleSubexponential_const (40) id) (alongScheduleSubexponential_input id)) (alongScheduleSubexponential_const (4) id))) (PrimeHowellBitCost.alongScheduleSubexponential_add (alongScheduleSubexponential_const (1) id) hJ)) (alongScheduleSubexponential_mul (alongScheduleSubexponential_mul (alongScheduleSubexponential_const (20) id) (alongScheduleSubexponential_input id)) (alongScheduleSubexponential_pow hJ (4))))
  have hM : AlongScheduleSubexponential (fun _ n => ExponentCostData.M n) id := by
    unfold ExponentCostData.M
    exact (PrimeHowellBitCost.alongScheduleSubexponential_add (PrimeHowellBitCost.alongScheduleSubexponential_add (alongScheduleSubexponential_mul (alongScheduleSubexponential_const (20) id) (alongScheduleSubexponential_input id)) (alongScheduleSubexponential_mul (alongScheduleSubexponential_mul (alongScheduleSubexponential_mul (alongScheduleSubexponential_const (40) id) (alongScheduleSubexponential_input id)) (alongScheduleSubexponential_pow hJ (4))) (PrimeHowellBitCost.alongScheduleSubexponential_add hW (alongScheduleSubexponential_const (1) id)))) (alongScheduleSubexponential_const (9) id))
  have hRf : AlongScheduleSubexponential (fun _ n => ExponentCostData.Rf n) id := by
    unfold ExponentCostData.Rf
    exact (PrimeHowellBitCost.alongScheduleSubexponential_add (PrimeHowellBitCost.alongScheduleSubexponential_add (PrimeHowellBitCost.alongScheduleSubexponential_add (alongScheduleSubexponential_mul (alongScheduleSubexponential_mul (alongScheduleSubexponential_const (2000000) id) (PrimeHowellBitCost.alongScheduleSubexponential_add (alongScheduleSubexponential_input id) (alongScheduleSubexponential_const (1) id))) (PrimeHowellBitCost.alongScheduleSubexponential_add (alongScheduleSubexponential_mul (alongScheduleSubexponential_const (40) id) (alongScheduleSubexponential_input id)) (alongScheduleSubexponential_const (4) id))) hJ) hW) (alongScheduleSubexponential_const (2) id))
  have hRp : AlongScheduleSubexponential (fun _ n => ExponentCostData.Rp n) id := by
    unfold ExponentCostData.Rp
    exact (PrimeHowellBitCost.alongScheduleSubexponential_add (PrimeHowellBitCost.alongScheduleSubexponential_add (PrimeHowellBitCost.alongScheduleSubexponential_add hJ hM) (alongScheduleSubexponential_mul (alongScheduleSubexponential_const (10) id) (alongScheduleSubexponential_input id))) (alongScheduleSubexponential_mul (alongScheduleSubexponential_mul (alongScheduleSubexponential_const (828) id) (PrimeHowellBitCost.alongScheduleSubexponential_add (alongScheduleSubexponential_input id) (alongScheduleSubexponential_const (1) id))) (PrimeHowellBitCost.alongScheduleSubexponential_add (alongScheduleSubexponential_mul (alongScheduleSubexponential_const (40) id) (alongScheduleSubexponential_input id)) (alongScheduleSubexponential_const (4) id))))
  have hRz : AlongScheduleSubexponential (fun _ n => ExponentCostData.Rz n) id := by
    unfold ExponentCostData.Rz
    exact (PrimeHowellBitCost.alongScheduleSubexponential_add (PrimeHowellBitCost.alongScheduleSubexponential_add (PrimeHowellBitCost.alongScheduleSubexponential_add (PrimeHowellBitCost.alongScheduleSubexponential_add hW (alongScheduleSubexponential_pow hJ (4))) hM) (alongScheduleSubexponential_mul (alongScheduleSubexponential_const (10) id) (alongScheduleSubexponential_input id))) (alongScheduleSubexponential_const (64) id))
  have hVf : AlongScheduleSubexponential (fun _ n => ExponentCostData.Vf n) id := by
    unfold ExponentCostData.Vf
    exact (alongScheduleSubexponential_mul (alongScheduleSubexponential_const (8) id) (alongScheduleSubexponential_pow (PrimeHowellBitCost.alongScheduleSubexponential_add hRf (alongScheduleSubexponential_const (1) id)) (2)))
  have hVp : AlongScheduleSubexponential (fun _ n => ExponentCostData.Vp n) id := by
    unfold ExponentCostData.Vp
    exact (alongScheduleSubexponential_mul (alongScheduleSubexponential_const (512) id) (alongScheduleSubexponential_pow (PrimeHowellBitCost.alongScheduleSubexponential_add hRp (alongScheduleSubexponential_const (1) id)) (2)))
  have hVz : AlongScheduleSubexponential (fun _ n => ExponentCostData.Vz n) id := by
    unfold ExponentCostData.Vz
    exact (alongScheduleSubexponential_mul (alongScheduleSubexponential_const (8192) id) (alongScheduleSubexponential_pow (PrimeHowellBitCost.alongScheduleSubexponential_add hRz (alongScheduleSubexponential_const (1) id)) (3)))
  have hVc : AlongScheduleSubexponential (fun _ n => ExponentCostData.Vc n) id := by
    unfold ExponentCostData.Vc
    exact (PrimeHowellBitCost.alongScheduleSubexponential_add (PrimeHowellBitCost.alongScheduleSubexponential_add (PrimeHowellBitCost.alongScheduleSubexponential_add (PrimeHowellBitCost.alongScheduleSubexponential_add (alongScheduleSubexponential_mul (alongScheduleSubexponential_const (14) id) hW) (alongScheduleSubexponential_const (7) id)) (alongScheduleSubexponential_mul (PrimeHowellBitCost.alongScheduleSubexponential_add (alongScheduleSubexponential_pow hJ (4)) (alongScheduleSubexponential_const (9) id)) (PrimeHowellBitCost.alongScheduleSubexponential_add (PrimeHowellBitCost.alongScheduleSubexponential_add (PrimeHowellBitCost.alongScheduleSubexponential_add hW hM) (alongScheduleSubexponential_mul (alongScheduleSubexponential_const (2) id) hJ)) (alongScheduleSubexponential_const (65) id)))) hW) (alongScheduleSubexponential_mul (alongScheduleSubexponential_const (2) id) (PrimeHowellBitCost.alongScheduleSubexponential_add (PrimeHowellBitCost.alongScheduleSubexponential_add hM (alongScheduleSubexponential_const (48) id)) (alongScheduleSubexponential_const (65) id))))
  have hCf : AlongScheduleSubexponential (fun _ n => ExponentCostData.Cf n) id := by
    unfold ExponentCostData.Cf
    exact (alongScheduleSubexponential_pow (alongScheduleSubexponential_mul (alongScheduleSubexponential_const (64) id) (alongScheduleSubexponential_pow (PrimeHowellBitCost.alongScheduleSubexponential_add hVf (alongScheduleSubexponential_const (1) id)) (3))) (100))
  have hCp : AlongScheduleSubexponential (fun _ n => ExponentCostData.Cp n) id := by
    unfold ExponentCostData.Cp
    exact (alongScheduleSubexponential_pow (alongScheduleSubexponential_mul (alongScheduleSubexponential_const (64) id) (alongScheduleSubexponential_pow (PrimeHowellBitCost.alongScheduleSubexponential_add hVp (alongScheduleSubexponential_const (1) id)) (3))) (100))
  have hCz : AlongScheduleSubexponential (fun _ n => ExponentCostData.Cz n) id := by
    unfold ExponentCostData.Cz
    exact (alongScheduleSubexponential_pow (alongScheduleSubexponential_mul (alongScheduleSubexponential_const (64) id) (alongScheduleSubexponential_pow (PrimeHowellBitCost.alongScheduleSubexponential_add hVz (alongScheduleSubexponential_const (1) id)) (3))) (100))
  have hCc : AlongScheduleSubexponential (fun _ n => ExponentCostData.Cc n) id := by
    unfold ExponentCostData.Cc
    exact (alongScheduleSubexponential_mul (PrimeHowellBitCost.alongScheduleSubexponential_add (alongScheduleSubexponential_mul (alongScheduleSubexponential_const (10) id) (alongScheduleSubexponential_input id)) (alongScheduleSubexponential_const (1) id)) (PrimeHowellBitCost.alongScheduleSubexponential_add (PrimeHowellBitCost.alongScheduleSubexponential_add (alongScheduleSubexponential_pow (alongScheduleSubexponential_mul (alongScheduleSubexponential_const (64) id) (alongScheduleSubexponential_pow (PrimeHowellBitCost.alongScheduleSubexponential_add (alongScheduleSubexponential_mul (alongScheduleSubexponential_const (8) id) (PrimeHowellBitCost.alongScheduleSubexponential_add (PrimeHowellBitCost.alongScheduleSubexponential_add hJ hW) hM)) (alongScheduleSubexponential_const (131) id)) (3))) ((dp log2E))) (alongScheduleSubexponential_mul (alongScheduleSubexponential_const (8000) id) (alongScheduleSubexponential_pow (PrimeHowellBitCost.alongScheduleSubexponential_add (PrimeHowellBitCost.alongScheduleSubexponential_add (PrimeHowellBitCost.alongScheduleSubexponential_add hJ hW) hM) (alongScheduleSubexponential_const (1) id)) (6)))) (alongScheduleSubexponential_const (53) id)))
  have hU : AlongScheduleSubexponential (fun _ n => ExponentCostData.U n) id := by
    unfold ExponentCostData.U
    exact (PrimeHowellBitCost.alongScheduleSubexponential_add (alongScheduleSubexponential_mul (alongScheduleSubexponential_mul (alongScheduleSubexponential_const (10) id) (alongScheduleSubexponential_input id)) (PrimeHowellBitCost.alongScheduleSubexponential_add (PrimeHowellBitCost.alongScheduleSubexponential_add (PrimeHowellBitCost.alongScheduleSubexponential_add (PrimeHowellBitCost.alongScheduleSubexponential_add (alongScheduleSubexponential_mul (alongScheduleSubexponential_const (2000) id) (alongScheduleSubexponential_pow (PrimeHowellBitCost.alongScheduleSubexponential_add (PrimeHowellBitCost.alongScheduleSubexponential_add hJ hW) (alongScheduleSubexponential_const (1) id)) (6))) (alongScheduleSubexponential_mul (alongScheduleSubexponential_const (7) id) hW)) (alongScheduleSubexponential_const (82) id)) (alongScheduleSubexponential_mul (PrimeHowellBitCost.alongScheduleSubexponential_add hW (alongScheduleSubexponential_const (1) id)) (PrimeHowellBitCost.alongScheduleSubexponential_add (alongScheduleSubexponential_mul (alongScheduleSubexponential_const (4) id) (alongScheduleSubexponential_pow hJ (4))) (alongScheduleSubexponential_const (6) id)))) (alongScheduleSubexponential_mul (alongScheduleSubexponential_mul (alongScheduleSubexponential_mul (alongScheduleSubexponential_const (4) id) (alongScheduleSubexponential_mul (alongScheduleSubexponential_const (10) id) (alongScheduleSubexponential_input id))) (alongScheduleSubexponential_pow hJ (4))) (PrimeHowellBitCost.alongScheduleSubexponential_add hW (alongScheduleSubexponential_const (1) id))))) (alongScheduleSubexponential_const (1) id))
  have hRw : AlongScheduleSubexponential (fun _ n => ExponentCostData.Rw n) id := by
    unfold ExponentCostData.Rw
    exact (PrimeHowellBitCost.alongScheduleSubexponential_add (PrimeHowellBitCost.alongScheduleSubexponential_add (PrimeHowellBitCost.alongScheduleSubexponential_add (alongScheduleSubexponential_pow (PrimeHowellBitCost.alongScheduleSubexponential_add hJ (alongScheduleSubexponential_const (1) id)) (3)) (alongScheduleSubexponential_mul (alongScheduleSubexponential_mul (alongScheduleSubexponential_const (2000000) id) (PrimeHowellBitCost.alongScheduleSubexponential_add (alongScheduleSubexponential_input id) (alongScheduleSubexponential_const (1) id))) (PrimeHowellBitCost.alongScheduleSubexponential_add (alongScheduleSubexponential_mul (alongScheduleSubexponential_const (40) id) (alongScheduleSubexponential_input id)) (alongScheduleSubexponential_const (4) id)))) (alongScheduleSubexponential_mul (alongScheduleSubexponential_const (4) id) (PrimeHowellBitCost.alongScheduleSubexponential_add (alongScheduleSubexponential_mul (alongScheduleSubexponential_const (40) id) (alongScheduleSubexponential_input id)) (alongScheduleSubexponential_const (4) id)))) (alongScheduleSubexponential_const (4) id))
  have hV : AlongScheduleSubexponential (fun _ n => ExponentCostData.V n) id := by
    unfold ExponentCostData.V
    exact (PrimeHowellBitCost.alongScheduleSubexponential_add (PrimeHowellBitCost.alongScheduleSubexponential_add (alongScheduleSubexponential_mul (alongScheduleSubexponential_const (16) id) (alongScheduleSubexponential_input id)) (alongScheduleSubexponential_const (64) id)) (alongScheduleSubexponential_mul (alongScheduleSubexponential_const (9 ^ 40) id) (alongScheduleSubexponential_pow (PrimeHowellBitCost.alongScheduleSubexponential_add (alongScheduleSubexponential_const (48) id) (alongScheduleSubexponential_input id)) (640))))
  have hP : AlongScheduleSubexponential (fun _ n => ExponentCostData.P n) id := by
    unfold ExponentCostData.P
    exact (PrimeHowellBitCost.alongScheduleSubexponential_add (alongScheduleSubexponential_mul (alongScheduleSubexponential_const (2) id) (alongScheduleSubexponential_pow (alongScheduleSubexponential_mul (alongScheduleSubexponential_const (64) id) (alongScheduleSubexponential_pow (PrimeHowellBitCost.alongScheduleSubexponential_add (alongScheduleSubexponential_mul (alongScheduleSubexponential_mul (alongScheduleSubexponential_const (4) id) hV) hV) (alongScheduleSubexponential_const (1) id)) (3))) (100))) (alongScheduleSubexponential_const (1) id))
  have hQ : AlongScheduleSubexponential (fun _ n => ExponentCostData.Q n) id := by
    unfold ExponentCostData.Q
    exact (alongScheduleSubexponential_pow (alongScheduleSubexponential_mul (alongScheduleSubexponential_const (64) id) (alongScheduleSubexponential_pow (PrimeHowellBitCost.alongScheduleSubexponential_add (PrimeHowellBitCost.alongScheduleSubexponential_add (alongScheduleSubexponential_const (48) id) (alongScheduleSubexponential_input id)) (alongScheduleSubexponential_const (1) id)) (3))) (100))
  have hWw : AlongScheduleSubexponential (fun _ n => ExponentCostData.Ww n) id := by
    unfold ExponentCostData.Ww
    exact (alongScheduleSubexponential_pow (alongScheduleSubexponential_mul (alongScheduleSubexponential_const (64) id) (alongScheduleSubexponential_pow (PrimeHowellBitCost.alongScheduleSubexponential_add (alongScheduleSubexponential_mul (alongScheduleSubexponential_const (3) id) (alongScheduleSubexponential_pow (PrimeHowellBitCost.alongScheduleSubexponential_add hRw (alongScheduleSubexponential_const (1) id)) (2))) (alongScheduleSubexponential_const (1) id)) (3))) (100))
  unfold setupExponentArithmeticBound
  exact (PrimeHowellBitCost.alongScheduleSubexponential_add (PrimeHowellBitCost.alongScheduleSubexponential_add (PrimeHowellBitCost.alongScheduleSubexponential_add (PrimeHowellBitCost.alongScheduleSubexponential_add (PrimeHowellBitCost.alongScheduleSubexponential_add (PrimeHowellBitCost.alongScheduleSubexponential_add (PrimeHowellBitCost.alongScheduleSubexponential_add (PrimeHowellBitCost.alongScheduleSubexponential_add hP hQ) hWw) (alongScheduleSubexponential_const (6) id)) hU) (alongScheduleSubexponential_mul (alongScheduleSubexponential_const (12) id) hM)) (alongScheduleSubexponential_mul (alongScheduleSubexponential_const (100) id) (alongScheduleSubexponential_input id))) (alongScheduleSubexponential_const (110) id)) (PrimeHowellBitCost.alongScheduleSubexponential_add (PrimeHowellBitCost.alongScheduleSubexponential_add (PrimeHowellBitCost.alongScheduleSubexponential_add (PrimeHowellBitCost.alongScheduleSubexponential_add (PrimeHowellBitCost.alongScheduleSubexponential_add hCf hCp) hCc) hCz) (alongScheduleSubexponential_mul (alongScheduleSubexponential_const (40) id) (PrimeHowellBitCost.alongScheduleSubexponential_add (PrimeHowellBitCost.alongScheduleSubexponential_add (PrimeHowellBitCost.alongScheduleSubexponential_add hVf hVp) hVc) hVz))) (alongScheduleSubexponential_const (312) id)))
open Factoring.Aux.Copied.PLib
theorem setup_exponent_caller_subexponential (k : Nat) (hk : 1 ≤ k) :
    ∃ C : Nat, ∀ (n r : Nat) (st : St), r ≤ n → st.sc 0 = n →
      let res := Cmd.run (setupExponentCaller r n) st
      res.1.sc 0 = ProductionExplicitExponent r n ∧ res.1.ar = st.ar ∧
        res.2 ≤ C*2^(n/k) := by
  obtain ⟨Ca, hCa⟩ := setupExponentArithmeticBound_subexponential k hk
  obtain ⟨Ct, hCt⟩ := topSet_scheduled_envelope k hk
  refine ⟨Ca+Ct, fun n r st hr hn => ?_⟩
  have hc := setup_exponent_caller_cost_uniform n r st hr hn
  dsimp only at hc ⊢
  refine ⟨hc.1, hc.2.1, ?_⟩
  let T := 5*((64*(lvlV (Kb K0u (ellOf n))+1)^3)^5+2)+1
  have hb : (Cmd.run (setupExponentCaller r n) st).2 ≤ setupExponentArithmeticBound n+T := by
    calc
      _ ≤ ExponentCostData.P n+ExponentCostData.Q n+T+ExponentCostData.Ww n+6+
          ExponentCostData.U n+12*ExponentCostData.M n+100*n+110+
          (ExponentCostData.Cf n+ExponentCostData.Cp n+ExponentCostData.Cc n+ExponentCostData.Cz n+
            40*(ExponentCostData.Vf n+ExponentCostData.Vp n+ExponentCostData.Vc n+ExponentCostData.Vz n)+312) := hc.2.2
      _ = setupExponentArithmeticBound n+T := by unfold setupExponentArithmeticBound; omega
  exact hb.trans ((Nat.add_le_add (hCa n) (hCt n)).trans_eq (by ring))
end TensorBoundaryBounds
