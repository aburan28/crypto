import ECDLPFamilyArithmeticCost
import ECDLPExponentPolynomialCost

namespace ECDLP.L72
open Factoring.Aux Ex ECDLP.L60 ECDLP.L65
def edgeNodesFromSetupE (r : Nat) : Ex := .mul (.lit (828*(r+1))) (XpE 2)

theorem eval_edgeNodesFromSetupE (r n : Nat) (σ : Nat → Nat) (A : Nat → Nat → Nat)
    (h11 : σ 11 = sOf n) :
    eval σ A (edgeNodesFromSetupE r) = (edgeFamily r).nodes n := by
  simp only [edgeNodesFromSetupE, eval, eval_XpE, h11]
  rfl

def edgeEPolyFromSetupE (r : Nat) : Ex :=
  .lett 1 (.var 5) (.lett 2 (.var 6) (.lett 3 (.var 13)
    (.lett 4 (edgeNodesFromSetupE r) NetFamily.ePolyE)))

theorem eval_edgeEPolyFromSetupE (r n K G mb : Nat)
    (σ : Nat → Nat) (A : Nat → Nat → Nat)
    (h0 : σ 0 = n) (h5 : σ 5 = K) (h6 : σ 6 = G)
    (h11 : σ 11 = sOf n) (h13 : σ 13 = mb) :
    eval σ A (edgeEPolyFromSetupE r) = (edgeFamily r).ePoly K G n mb := by
  let τ3 := Function.update (Function.update (Function.update σ 1 (σ 5)) 2 (σ 6)) 3 (σ 13)
  let τ := Function.update τ3 4 ((edgeFamily r).nodes n)
  have hi : τ3 11 = sOf n := by
    simpa only [τ3, Function.update_of_ne (by decide : 11 ≠ 3),
      Function.update_of_ne (by decide : 11 ≠ 2),
      Function.update_of_ne (by decide : 11 ≠ 1)] using h11
  have hn := eval_edgeNodesFromSetupE r n τ3 A hi
  have he : eval σ A (edgeEPolyFromSetupE r) = eval τ A NetFamily.ePolyE := by
    rw [edgeEPolyFromSetupE, eval_lett, eval_lett, eval_lett, eval_lett]
    change eval (Function.update τ3 4 (eval τ3 A (edgeNodesFromSetupE r))) A NetFamily.ePolyE = _
    rw [hn]
  have hnodes : τ 4 = (edgeFamily r).nodes (τ 0) := by
    simp only [τ, τ3, Function.update_self,
      Function.update_of_ne (by decide : 0 ≠ 4), Function.update_of_ne (by decide : 0 ≠ 3),
      Function.update_of_ne (by decide : 0 ≠ 2), Function.update_of_ne (by decide : 0 ≠ 1), h0]
  calc
    _ = eval τ A NetFamily.ePolyE := he
    _ = (edgeFamily r).ePoly (τ 1) (τ 2) (τ 0) (τ 3) :=
      NetFamily.eval_ePolyE_family (edgeFamily r) τ A hnodes
    _ = (edgeFamily r).ePoly K G n mb := by
      simp [τ, τ3, h0, h5, h6, h13]
end ECDLP.L72

namespace ECDLP.L72
open Factoring.Aux Ex SB ECDLP.L60 ECDLP.L65
theorem edgeEPolyFromSetupE_bdd_numeric (r R : Nat)
    (σ : Nat → Nat) (A : Nat → Nat → Nat)
    (h0 : σ 0 ≤ R) (h5 : σ 5 ≤ R) (h6 : σ 6 ≤ R) (h13 : σ 13 ≤ R)
    (hnodes : 828*(r+1)*(2^σ 11)^2 ≤ R) :
    Bdd (512*(R+1)^2) σ A (edgeEPolyFromSetupE r) := by
  let τ3 := Function.update (Function.update (Function.update σ 1 (σ 5)) 2 (σ 6)) 3 (σ 13)
  have hcoef : 828*(r+1) ≤ R :=
    (Nat.le_mul_of_pos_right _ (by positivity)).trans hnodes
  have hR : 2 ≤ R := by omega
  have hR2 : R ≤ (R+1)^2 :=
    (Nat.le_succ R).trans (Nat.le_self_pow (by decide) _)
  have hRV : R ≤ 512*(R+1)^2 :=
    hR2.trans (Nat.le_mul_of_pos_left _ (by decide))
  have bnodes : Bdd R τ3 A (edgeNodesFromSetupE r) :=
    scaled_pow2_bdd (828*(r+1)) 2 11 20 R τ3 A (by decide) (by omega) hR
      (by simpa [τ3] using hnodes)
  apply B_lett (B_var (h5.trans hRV))
  apply B_lett
  · apply B_var
    change σ 6 ≤ 512*(R+1)^2
    exact h6.trans hRV
  apply B_lett
  · apply B_var
    change σ 13 ≤ 512*(R+1)^2
    exact h13.trans hRV
  apply B_lett
  · exact UCost.Bdd_mono hRV A (edgeNodesFromSetupE r) τ3 bnodes
  apply NetFamily.ePolyE_bdd _ A R
  intro i hi
  interval_cases i
  · change σ 0 ≤ R; exact h0
  · change σ 5 ≤ R; exact h5
  · change σ 6 ≤ R; exact h6
  · change σ 13 ≤ R; exact h13
  · change eval τ3 A (edgeNodesFromSetupE r) ≤ R
    exact eval_le_of_Bdd A (edgeNodesFromSetupE r) τ3 bnodes

theorem edgeEPolyFromSetupE_dp (r : Nat) : dp (edgeEPolyFromSetupE r) ≤ 100 := by
  simp only [edgeEPolyFromSetupE, edgeNodesFromSetupE, NetFamily.ePolyE,
    XpE, log2E, pow2, dp]
  omega

theorem edgeEPolyFromSetupE_cost_numeric (r R : Nat)
    (σ : Nat → Nat) (A : Nat → Nat → Nat)
    (h0 : σ 0 ≤ R) (h5 : σ 5 ≤ R) (h6 : σ 6 ≤ R) (h13 : σ 13 ≤ R)
    (hnodes : 828*(r+1)*(2^σ 11)^2 ≤ R) :
    cost σ A (edgeEPolyFromSetupE r) ≤ (64*(512*(R+1)^2+1)^3)^100 := by
  have hb := edgeEPolyFromSetupE_bdd_numeric r R σ A h0 h5 h6 h13 hnodes
  exact (cost_le_of_Bdd A (edgeEPolyFromSetupE r) σ hb).trans
    (Nat.pow_le_pow_right (by positivity) (edgeEPolyFromSetupE_dp r))
end ECDLP.L72

namespace TensorBoundaryBounds
open Factoring.Aux Ex ECDLP.L60 ECDLP.L65 ECDLP.L72

theorem edgeEPolyFromSetupE_bdd_uniform (n r L : Nat) (hr : r ≤ n) (hL : L ≤ 10*n)
    (σ : Nat → Nat) (A : Nat → Nat → Nat)
    (h0 : σ 0 = L) (h5 : σ 5 = Kb K0u (ellOf L))
    (h6 : σ 6 = Gs K0u (ellOf L)) (h11 : σ 11 = sOf L)
    (h13 : σ 13 = (edgeFamily r).mbn K0u (ellOf L) L) :
    let J := 3*(48+10*n)^8
    let W := 10000000*(n+1)*(40*n+4)*(1+J)+20*n*J^4
    let M := 20*n+40*n*J^4*(W+1)+9
    let R := J+M+10*n+828*(n+1)*(40*n+4)
    Bdd (512*(R+1)^2) σ A (edgeEPolyFromSetupE r) := by
  let J := 3*(48+10*n)^8
  let W := 10000000*(n+1)*(40*n+4)*(1+J)+20*n*J^4
  let M := 20*n+40*n*J^4*(W+1)+9
  let R := J+M+10*n+828*(n+1)*(40*n+4)
  obtain ⟨_, hG, _, _⟩ := edge_chain_uniform_parameters n r L hr hL
  change Gs K0u (ellOf L) ≤ J at hG
  have hM : (edgeFamily r).mbn K0u (ellOf L) L ≤ M := edge_chain_mbn_uniform n r L hr hL
  have hK : Kb K0u (ellOf L) ≤ J := (K_le_G _).trans hG
  have hx : Xs L^2 ≤ 40*n+4 :=
    ((Nat.pow_le_pow_right (Xs_pos L) (by decide : 2 ≤ 4)).trans (Xs_X4_le L)).trans (by omega)
  have hnodes : 828*(r+1)*(2^σ 11)^2 ≤ 828*(n+1)*(40*n+4) := by
    rw [h11]
    exact Nat.mul_le_mul (Nat.mul_le_mul_left 828 (Nat.add_le_add_right hr 1)) hx
  apply edgeEPolyFromSetupE_bdd_numeric r R σ A
  · rw [h0]; dsimp only [R]; omega
  · rw [h5]; exact hK.trans (by dsimp only [R]; omega)
  · rw [h6]; exact hG.trans (by dsimp only [R]; omega)
  · rw [h13]; exact hM.trans (by dsimp only [R]; omega)
  · exact hnodes.trans (Nat.le_add_left _ _)

theorem edgeEPolyFromSetupE_cost_uniform (n r L : Nat) (hr : r ≤ n) (hL : L ≤ 10*n)
    (σ : Nat → Nat) (A : Nat → Nat → Nat)
    (h0 : σ 0 = L) (h5 : σ 5 = Kb K0u (ellOf L))
    (h6 : σ 6 = Gs K0u (ellOf L)) (h11 : σ 11 = sOf L)
    (h13 : σ 13 = (edgeFamily r).mbn K0u (ellOf L) L) :
    let J := 3*(48+10*n)^8
    let W := 10000000*(n+1)*(40*n+4)*(1+J)+20*n*J^4
    let M := 20*n+40*n*J^4*(W+1)+9
    let R := J+M+10*n+828*(n+1)*(40*n+4)
    cost σ A (edgeEPolyFromSetupE r) ≤ (64*(512*(R+1)^2+1)^3)^100 := by
  have hb := edgeEPolyFromSetupE_bdd_uniform n r L hr hL σ A h0 h5 h6 h11 h13
  exact (cost_le_of_Bdd A (edgeEPolyFromSetupE r) σ hb).trans
    (Nat.pow_le_pow_right (by positivity) (edgeEPolyFromSetupE_dp r))
end TensorBoundaryBounds
