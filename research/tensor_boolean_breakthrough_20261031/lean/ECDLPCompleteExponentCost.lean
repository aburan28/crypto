import ECDLPSetupExponentCaller
import ECDLPChainValueBound

namespace TensorBoundaryBounds
open Factoring.Aux Ex ECDLP.L60 ECDLP.L65 ECDLP.L72
 theorem edgeExponentBodyE_cost_uniform (n r L : Nat) (hr : r ≤ n) (hL : L ≤ 10*n)
    (σ : Nat → Nat) (A : Nat → Nat → Nat)
    (h0 : σ 0 = L) (h5 : σ 5 = Kb K0u (ellOf L))
    (h6 : σ 6 = Gs K0u (ellOf L)) (h11 : σ 11 = sOf L)
    (h307 : σ 307 = ellOf L)
    (h12 : σ 12 = (edgeFamily r).Ltop (Kb K0u (ellOf L)) (Gs K0u (ellOf L)) L)
    (h13 : σ 13 = (edgeFamily r).mbn K0u (ellOf L) L) :
    let J := 3*(48+10*n)^8
    let W := 10000000*(n+1)*(40*n+4)*(1+J)+20*n*J^4
    let M := 20*n+40*n*J^4*(W+1)+9
    let Rf := 2000000*(n+1)*(40*n+4)+J+W+2
    let Rp := J+M+10*n+828*(n+1)*(40*n+4)
    let Rz := W+J^4+M+10*n+64
    let Vf := 8*(Rf+1)^2
    let Vp := 512*(Rp+1)^2
    let Vz := 8192*(Rz+1)^3
    let Vc := 14*W+7+(J^4+9)*(W+M+2*J+65)+W+2*(M+48+65)
    let Cf := (64*(Vf+1)^3)^100
    let Cp := (64*(Vp+1)^3)^100
    let Cz := (64*(Vz+1)^3)^100
    let Cc := (10*n+1)*((64*(8*(J+W+M)+131)^3)^dp log2E+8000*(J+W+M+1)^6+53)
    cost σ A (edgeExponentBodyE r (ellOf L) n) ≤ Cf+Cp+Cc+Cz+40*(Vf+Vp+Vc+Vz)+312 := by
  let J := 3*(48+10*n)^8
  let W := 10000000*(n+1)*(40*n+4)*(1+J)+20*n*J^4
  let M := 20*n+40*n*J^4*(W+1)+9
  let Rf := 2000000*(n+1)*(40*n+4)+J+W+2
  let Rp := J+M+10*n+828*(n+1)*(40*n+4)
  let Rz := W+J^4+M+10*n+64
  let Vf := 8*(Rf+1)^2
  let Vp := 512*(Rp+1)^2
  let Vz := 8192*(Rz+1)^3
  let Vc := 14*W+7+(J^4+9)*(W+M+2*J+65)+W+2*(M+48+65)
  let Cf := (64*(Vf+1)^3)^100
  let Cp := (64*(Vp+1)^3)^100
  let Cz := (64*(Vz+1)^3)^100
  let Cc := (10*n+1)*((64*(8*(J+W+M)+131)^3)^dp log2E+8000*(J+W+M+1)^6+53)
  have bf := edgeEFamFromWidth_bdd_uniform n r L hr hL σ A h5 h6 h11 h12
  have bp := edgeEPolyFromSetupE_bdd_uniform n r L hr hL σ A h0 h5 h6 h11 h13
  have bz := edgeZPFromSetupE_bdd_uniform n r L hr hL σ A h0 h5 h6 h11 h13 h307
  have vf : eval σ A (edgeEFamFromWidth r) ≤ Vf := eval_le_of_Bdd A _ σ bf
  have vp : eval σ A (edgeEPolyFromSetupE r) ≤ Vp := eval_le_of_Bdd A _ σ bp
  have vz : eval σ A (edgeZPFromSetupE r) ≤ Vz := eval_le_of_Bdd A _ σ bz
  have cf : cost σ A (edgeEFamFromWidth r) ≤ Cf :=
    edgeEFamFromWidth_cost_uniform n r L hr hL σ A h5 h6 h11 h12
  have cp : cost σ A (edgeEPolyFromSetupE r) ≤ Cp :=
    edgeEPolyFromSetupE_cost_uniform n r L hr hL σ A h0 h5 h6 h11 h13
  have cz : cost σ A (edgeZPFromSetupE r) ≤ Cz :=
    edgeZPFromSetupE_cost_uniform n r L hr hL σ A h0 h5 h6 h11 h13 h307
  have cc : cost σ A (chainMaxE K0u (ellOf L) 12 13 14 (log2BudgetE (380+66*(n+1)))) ≤ Cc :=
    edge_chainMaxE_cost_uniform n r L 12 13 14 hr hL (by decide) (by decide) σ A h12 h13
  obtain ⟨_, hg, _, hw⟩ := edge_chain_uniform_parameters n r L hr hL
  have hm : (edgeFamily r).mbn K0u (ellOf L) L ≤ M := edge_chain_mbn_uniform n r L hr hL
  have hc := chainMax_value_polynomial K0u W J
    ((edgeFamily r).mbn K0u (ellOf L) L) (ellOf L)
    ((edgeFamily r).Ltop (Kb K0u (ellOf L)) (Gs K0u (ellOf L)) L)
    (by decide) ((K_le_G _).trans hg) hw
  have vc : eval σ A (chainMaxE K0u (ellOf L) 12 13 14 (log2BudgetE (380+66*(n+1)))) ≤ Vc := by
    rw [edge_chainMaxE_budget_eval n r L 12 13 14 hr hL (by decide) (by decide) σ A h12 h13]
    exact hc.trans (by dsimp only [Vc]; gcongr)
  rw [edgeExponentBodyE_cost]
  change _ ≤ Cf+Cp+Cc+Cz+40*(Vf+Vp+Vc+Vz)+312
  omega
 theorem edgeExponentSharedE_cost_uniform (n r L : Nat) (hr : r ≤ n) (hL : L ≤ 10*n)
    (σ : Nat → Nat) (A : Nat → Nat → Nat)
    (h0 : σ 0 = L) (h5 : σ 5 = Kb K0u (ellOf L))
    (h6 : σ 6 = Gs K0u (ellOf L)) (h11 : σ 11 = sOf L)
    (h307 : σ 307 = ellOf L)
    (h12 : σ 12 = (edgeFamily r).Ltop (Kb K0u (ellOf L)) (Gs K0u (ellOf L)) L) :
    let J := 3*(48+10*n)^8
    let W := 10000000*(n+1)*(40*n+4)*(1+J)+20*n*J^4
    let M := 20*n+40*n*J^4*(W+1)+9
    let Rf := 2000000*(n+1)*(40*n+4)+J+W+2
    let Rp := J+M+10*n+828*(n+1)*(40*n+4)
    let Rz := W+J^4+M+10*n+64
    let Vf := 8*(Rf+1)^2
    let Vp := 512*(Rp+1)^2
    let Vz := 8192*(Rz+1)^3
    let Vc := 14*W+7+(J^4+9)*(W+M+2*J+65)+W+2*(M+48+65)
    let Cf := (64*(Vf+1)^3)^100
    let Cp := (64*(Vp+1)^3)^100
    let Cz := (64*(Vz+1)^3)^100
    let Cc := (10*n+1)*((64*(8*(J+W+M)+131)^3)^dp log2E+8000*(J+W+M+1)^6+53)
    let U := 10*n*(2000*(J+W+1)^6+7*W+82+(W+1)*(4*J^4+6)+4*(10*n)*J^4*(W+1))+1
    cost σ A (edgeExponentSharedE r (ellOf L) n) ≤
      U+12*M+100*n+110+(Cf+Cp+Cc+Cz+40*(Vf+Vp+Vc+Vz)+312) := by
  let τ := Function.update σ 13 ((edgeFamily r).mbn K0u (ellOf L) L)
  have ht : ∀ i, i ≠ 13 → τ i = σ i := by
    intro i hi
    exact Function.update_of_ne hi _ _
  have hm := NetFamily.eval_mbnE_family (edgeFamily r) K0u (ellOf L) L 0 12 13 σ A
    (by decide) h0 h12
  have hc := edgeExponentBodyE_cost_uniform n r L hr hL τ A
    ((ht 0 (by decide)).trans h0) ((ht 5 (by decide)).trans h5)
    ((ht 6 (by decide)).trans h6) ((ht 11 (by decide)).trans h11)
    ((ht 307 (by decide)).trans h307) ((ht 12 (by decide)).trans h12)
    (Function.update_self _ _ _)
  have hb := edge_mbnE_cost_uniform n r L 0 12 13 hr hL σ A (by decide) h0 h12
  rw [edgeExponentSharedE, cost, hm]
  dsimp only at hb hc ⊢
  change cost σ A (mbnE K0u (ellOf L) 0 12 13) + cost τ A (edgeExponentBodyE r (ellOf L) n) + 12 ≤ _
  exact (Nat.add_le_add_right (Nat.add_le_add hb hc) 12).trans (by omega)
open Factoring.Aux.Copied.PLib
 theorem setup_exponent_caller_cost_uniform (n r : Nat) (st : St)
    (hr : r ≤ n) (hn : st.sc 0 = n) :
    let J := 3*(48+10*n)^8
    let W := 10000000*(n+1)*(40*n+4)*(1+J)+20*n*J^4
    let M := 20*n+40*n*J^4*(W+1)+9
    let Rf := 2000000*(n+1)*(40*n+4)+J+W+2
    let Rp := J+M+10*n+828*(n+1)*(40*n+4)
    let Rz := W+J^4+M+10*n+64
    let Vf := 8*(Rf+1)^2
    let Vp := 512*(Rp+1)^2
    let Vz := 8192*(Rz+1)^3
    let Vc := 14*W+7+(J^4+9)*(W+M+2*J+65)+W+2*(M+48+65)
    let Cf := (64*(Vf+1)^3)^100
    let Cp := (64*(Vp+1)^3)^100
    let Cz := (64*(Vz+1)^3)^100
    let Cc := (10*n+1)*((64*(8*(J+W+M)+131)^3)^dp log2E+8000*(J+W+M+1)^6+53)
    let U := 10*n*(2000*(J+W+1)^6+7*W+82+(W+1)*(4*J^4+6)+4*(10*n)*J^4*(W+1))+1
    let Rw := (J+1)^3+2000000*(n+1)*(40*n+4)+4*(40*n+4)+4
    let P := 2*Factoring.Aux.UCost.PB (16*n+64+9^40*(48+n)^640)+1
    let Q := (64*(48+n+1)^3)^100
    let T := 5*((64*(lvlV (Kb K0u (ellOf n))+1)^3)^5+2)+1
    let Ww := (64*(3*(Rw+1)^2+1)^3)^100
    let res := Cmd.run (setupExponentCaller r n) st
    res.1.sc 0 = ProductionExplicitExponent r n ∧ res.1.ar = st.ar ∧
      res.2 ≤ P+Q+T+Ww+6+U+12*M+100*n+110+(Cf+Cp+Cc+Cz+40*(Vf+Vp+Vc+Vz)+312) := by
  have hp := setup_width_prefix_full_spec r st (by omega)
  dsimp only at hp
  rw [hn] at hp
  have he := edgeExponentSharedE_cost_uniform n r n hr (by omega)
    (Cmd.run (setupWidthPrefix r) st).1.sc (Cmd.run (setupWidthPrefix r) st).1.ar
    hp.1 hp.2.2.2.2.2.1 hp.2.2.2.2.2.2.1 hp.2.2.2.2.2.2.2 hp.2.2.1 hp.2.1
  have hc := setup_exponent_caller_spec n r st hr hn
  dsimp only at hc he ⊢
  refine ⟨hc.1, hc.2.1, ?_⟩
  have hb := hp.2.2.2.2.1
  exact hc.2.2.trans ((Nat.add_le_add_right (Nat.add_le_add hb he) 1).trans (by omega))
end TensorBoundaryBounds
