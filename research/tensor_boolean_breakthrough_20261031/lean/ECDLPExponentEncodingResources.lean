import ECDLPExponentWrapperRate
import FactoringAux.Copied.PlibFn
import ECDLP.L80_Bits

namespace TensorBoundaryBounds
open Factoring.Aux Factoring.Aux.Copied Factoring.Aux.Copied.PLib
theorem productionExplicitExponent_value_subexponential (k : Nat) (hk : 1 ≤ k) :
    ∃ C : Nat, ∀ n r, r ≤ n → ProductionExplicitExponent r n ≤ C*2^(n/k) := by
  obtain ⟨A, hA⟩ := setup_exponent_wrapDec_subexponential k hk
  obtain ⟨B, hB⟩ := alongScheduleSubexponential_input id k hk
  refine ⟨A+B, fun n r hr => ?_⟩
  let xs : List Bool := List.replicate n false
  have hlen : xs.length = n := List.length_replicate
  have hr' : r ≤ xs.length := by rw [hlen]; exact hr
  obtain ⟨hout, hcost⟩ := hA r xs hr'
  have hv := outLen_le (wrapDec (setupExponentCaller r xs.length)) xs
  rw [hout, hlen] at hv
  rw [hlen] at hcost
  have hn := hB n
  nlinarith only [hv, hcost, hn]
end TensorBoundaryBounds
namespace Factoring.Aux.Copied.PLib
open Factoring.Aux Trial
theorem outOf_eq_bitsW_numCells (mu : Memory) :
    outOf mu = bitsW (mu 0) (numCells mu 1 (mu 0)) := by
  rw [bitsW_eq_ofFn]
  unfold outOf
  congr 1
  funext i
  rw [testBit_numCells mu (mu 0) 1 i.val i.isLt]
  simp only [Nat.add_comm]
theorem valL_outOf_eq_numCells (mu : Memory) :
    valL (outOf mu) = numCells mu 1 (mu 0) := by
  rw [outOf_eq_bitsW_numCells, valL_bitsW]
  exact Nat.mod_eq_of_lt (numCells_lt mu 1 (mu 0))
end Factoring.Aux.Copied.PLib
namespace ECDLP.L80
open ECDLP.L76 Factoring.Aux Factoring.Aux.Copied Factoring.Aux.Copied.PLib
def initializedBitsC (dst vS : Nat) : Cmd := .seq (oneA 60) (bitsC dst vS)
theorem initializedBitsC_run (dst vS : Nat) (hd : dst ≠ 60)
    (hvK : ¬ ZK vS) (hvB : ¬ Zb vS) (hv710 : vS ≠ 710)
    (st : St) (w : Nat) (hW : st.sc 710 = w) (hw : 1 ≤ w) :
    let res := Cmd.run (initializedBitsC dst vS) st
    V (res.1.ar dst) w = st.sc vS % 2^w ∧
    res.1.sc 710 = w ∧ res.1.sc vS = st.sc vS ∧
    res.2 ≤ 10*w+14+st.sc vS*(25*w+11) := by
  let t := (Cmd.run (oneA 60) st).1
  obtain ⟨_, hone, _, hkeep, hcost⟩ := oneA_run 60 st w hW hw
  have htW : t.sc 710 = w := (hkeep 710 (by simp [ZK, ZC])).trans hW
  have htS : t.sc vS = st.sc vS := hkeep vS hvK
  have hb := bitsC_run dst vS hd hvB hv710 t w htW hone
  dsimp only at hb
  rw [initializedBitsC, Cmd.run_seq]
  refine ⟨?_, ?_, ?_, ?_⟩
  · simpa only [htS] using hb.1
  · exact (hb.2.2.1 710 (by simp [Zb, ZC, ZA])).trans htW
  · exact (hb.2.2.1 vS hvB).trans htS
  · change (Cmd.run (oneA 60) st).2+(Cmd.run (bitsC dst vS) t).2+1 ≤ _
    have hc := hb.2.2.2
    rw [htS] at hc
    omega
end ECDLP.L80
