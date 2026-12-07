import MachineHistoryPreparedParser

/-! Source-execution cost contracts. Input representation and scheduling premises remain explicit; adaptive input generation and complete bit execution are separate obligations. -/

namespace Factoring.Aux.Copied.PLib
open Factoring.Aux.Ex
open scoped BigOperators
theorem prepared_historyPositions_cost (B n source input payload output flags positions k N : ℕ)
    (hsi : source ≠ input) (hsp : source ≠ payload) (hso : source ≠ output) (hsf : source ≠ flags)
    (hip : input ≠ payload) (hpo : payload ≠ output)
    (hk : 4 ≤ k) (hv : (taggedLabelArray input payload output).nvars ≤ k)
    (st : St) (offset len : ℕ → ℕ)
    (hcount : st.ar source 0 = N) (hstart : offset 0 = 1)
    (hoff : ∀ j < N, offset (j+1) = offset j + (len j+1))
    (hlen : ∀ j < N, st.ar source (offset j) = len j) :
    (Cmd.run (.seq (prepareHistoryParser (Nat.size B+1) (2*B) (n+1))
      (historyPositions source input payload output flags positions k)) st).2 ≤
      (∑ j ∈ Finset.range N,
        ((n+1)*(105+(Nat.size B+1)*(10*2^((Nat.size B+1))+2*(Nat.size B+1)+59+4*(n+1))+1)+
          98+31*(n+1)+2*(Nat.size B+1)*(2*(n+1)+6)+4*(len j-1)+14*(len j+1)+31))+11*N+25 := by
  let t := ((st.setSc 0 (Nat.size B+1)).setSc 2 (2*B)).setSc 3 (n+1)
  have hc := historyPositions_cost source input payload output flags positions k N
    hsi hsp hso hsf hip hpo hk hv t offset len hcount hstart hoff hlen
  have h0 : t.sc 0 = Nat.size B+1 := by simp [t]
  have h3 : t.sc 3 = n+1 := by simp [t]
  rw [h0,h3] at hc
  simp only [Cmd.run_seq, prepareHistoryParser_run]
  change 5+(Cmd.run (historyPositions source input payload output flags positions k) t).2+1 ≤ _
  omega
end Factoring.Aux.Copied.PLib
