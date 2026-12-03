import ECDLPCompleteExponent
import ECDLPSetupWidth
import ECDLPChainCompiled

namespace TensorBoundaryBounds
open Factoring.Aux Ex ECDLP.L60 ECDLP.L65 ECDLP.L72
open Factoring.Aux.Copied.PLib

theorem eval_edgeExponent_after_setup (n r : Nat) (st : St)
    (hr : r ≤ n) (hn : st.sc 0 = n) :
    let s := (Cmd.run (setupWidthPrefix r) st).1
    eval s.sc s.ar (edgeExponentSharedE r (ellOf n) n) = ProductionExplicitExponent r n := by
  have hp := setup_width_prefix_full_spec r st (by omega)
  dsimp only at hp
  rw [hn] at hp
  exact eval_edgeExponentSharedE n r n hr (by omega) _ _ hp.1
    hp.2.2.2.2.2.1 hp.2.2.2.2.2.2.1 hp.2.2.2.2.2.2.2 hp.2.2.1 hp.2.1

theorem edgeExponentSharedE_vb (r d n t : Nat) (ht : 913 ≤ t) (hd : 14+3*d ≤ t) :
    VB t (edgeExponentSharedE r d n) := by
  have hm := mbnE_vb K0u d 0 12 13 t (by omega) (by omega) (by omega)
  have hc := chainMaxE_vb K0u (log2BudgetE (380+66*(n+1))) t (by omega)
    (log2BudgetE_vb _ t ht) d 12 13 14 (by omega) (by omega) hd
  simp only [edgeExponentSharedE, edgeExponentBodyE, VB, hm, hc,
    edgeEFamFromWidth, eFamFromWidthE, edgeU, edgeW, XpE, pow2,
    edgeEPolyFromSetupE, edgeNodesFromSetupE, NetFamily.ePolyE,
    edgeZPFromSetupE, zPFromComponentsE, edgeWnFromSetupE, fourthPowerE, log2E,
    VB, true_and, and_true]
  omega

def setupExponentCaller (r n : Nat) : Cmd :=
  .seq (setupWidthPrefix r)
    (comp (edgeExponentSharedE r (ellOf n) n) 0 (max 913 (14+3*ellOf n)))

theorem setup_exponent_caller_spec (n r : Nat) (st : St)
    (hr : r ≤ n) (hn : st.sc 0 = n) :
    let pre := Cmd.run (setupWidthPrefix r) st
    let res := Cmd.run (setupExponentCaller r n) st
    res.1.sc 0 = ProductionExplicitExponent r n ∧ res.1.ar = st.ar ∧
      res.2 ≤ pre.2 + cost pre.1.sc pre.1.ar (edgeExponentSharedE r (ellOf n) n) + 1 := by
  obtain ⟨s1, c1, hpRun⟩ : ∃ s c, Cmd.run (setupWidthPrefix r) st = (s,c) :=
    ⟨_, _, Prod.mk.eta.symm⟩
  have hp := setup_width_prefix_full_spec r st (by omega)
  dsimp only at hp
  rw [hpRun] at hp
  have he := eval_edgeExponent_after_setup n r st hr hn
  dsimp only at he
  rw [hpRun] at he
  let e := edgeExponentSharedE r (ellOf n) n
  let t := max 913 (14+3*ellOf n)
  have hv : VB t e := edgeExponentSharedE_vb r (ellOf n) n t
    (Nat.le_max_left _ _) (Nat.le_max_right _ _)
  have hc := comp_spec e 0 t s1 hv (by dsimp only [t]; omega)
  obtain ⟨s2, c2, hcRun⟩ : ∃ s c, Cmd.run (comp e 0 t) s1 = (s,c) :=
    ⟨_, _, Prod.mk.eta.symm⟩
  dsimp only [Wr] at hc
  rw [hcRun] at hc
  have hrun : Cmd.run (setupExponentCaller r n) st = (s2,c1+c2+1) :=
    Cmd.run_seq_of_results hpRun hcRun
  dsimp only
  rw [hpRun, hrun]
  exact ⟨hc.1.trans he, hc.2.2.1.trans hp.2.2.2.1,
    Nat.add_le_add_right (Nat.add_le_add_left hc.2.2.2 c1) 1⟩
end TensorBoundaryBounds
