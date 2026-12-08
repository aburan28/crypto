import ECDLPSetupWidth

namespace TensorBoundaryBounds
open Factoring.Aux Ex Uni UCost ECDLP.L60 ECDLP.L65
open Factoring.Aux.Copied.PLib

/-- Actual setup followed by the existing computed exponent caller. -/
def setupChainCaller (r n : Nat) : Cmd :=
  .seq (setupWidthPrefix r)
    (comp (zCE K0u (ellOf n) 0 12 13 (380+66*(n+1))) 0
      (max 913 (max 1 (max 13 (14+3*ellOf n)))))

/-- Closed command-cost bound with setup inputs computed, rather than preloaded. -/
theorem setup_chain_caller_spec (n r : Nat) (st : St) (hr : r ≤ n) (hn : st.sc 0 = n) :
    let J := 3*(48+10*n)^8
    let Rw := (J+1)^3+2000000*(n+1)*(40*n+4)+4*(40*n+4)+4
    let P := 2*PB (16*n+64+9^40*(48+n)^640)+1
    let Q := (64*(48+n+1)^3)^100
    let T := 5*((64*(lvlV (Kb K0u (ellOf n))+1)^3)^5+2)+1
    let Ww := (64*(3*(Rw+1)^2+1)^3)^100
    let W := 10000000*(n+1)*(40*n+4)*(1+J)+20*n*J^4
    let B := 20*n+40*n*J^4*(W+1)+9
    let R := J+W+B
    let U := 10*n*(2000*(J+W+1)^6+7*W+82+(W+1)*(4*J^4+6)+4*(10*n)*J^4*(W+1))+1
    let C := U+12*B+100*n+110+(10*n+1)*((64*(8*R+131)^3)^dp log2E+8000*(R+1)^6+53)
    let res := Cmd.run (setupChainCaller r n) st
    res.1.sc 0 = (edgeFamily r).zC (ellOf n) n ∧
    res.1.ar = st.ar ∧ res.2 ≤ P+Q+T+Ww+C+6 := by
  obtain ⟨s1, c1, hpRun⟩ : ∃ s c, Cmd.run (setupWidthPrefix r) st = (s,c) :=
    ⟨_, _, Prod.mk.eta.symm⟩
  have hp := setup_width_prefix_spec r st (by omega)
  dsimp only at hp
  rw [hn, hpRun] at hp
  let cmd := comp (zCE K0u (ellOf n) 0 12 13 (380+66*(n+1))) 0
    (max 913 (max 1 (max 13 (14+3*ellOf n))))
  obtain ⟨s2, c2, hcRun⟩ : ∃ s c, Cmd.run cmd s1 = (s,c) :=
    ⟨_, _, Prod.mk.eta.symm⟩
  have hc := edge_zCE_comp_spec n r n 0 12 13 hr (by omega) s1
    (by norm_num) hp.1 hp.2.1
  dsimp only [Wr] at hc
  rw [hcRun] at hc
  have hrun : Cmd.run (setupChainCaller r n) st = (s2,c1+c2+1) :=
    Cmd.run_seq_of_results hpRun hcRun
  dsimp only
  rw [hrun]
  refine ⟨hc.1, hc.2.2.1.trans hp.2.2.2.1, ?_⟩
  have hpc := hp.2.2.2.2
  have hcc := hc.2.2.2
  omega
end TensorBoundaryBounds
