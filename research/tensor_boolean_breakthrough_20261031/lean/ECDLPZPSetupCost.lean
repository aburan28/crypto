import ECDLPFamilyArithmeticCost
import ECDLPZPArithmeticCost
import ECDLPFourthPowerCost

namespace ECDLP.L72
open Factoring.Aux Ex ECDLP.L60 ECDLP.L65
/-- Original Wn with the middle product reassociated to reuse scaled powers. -/
def edgeWnFromSetupE (r : Nat) : Ex :=
  .add (.add (.mul (.lit (cE r)) (XpE 4))
    (.mul (.var 6) (.mul (.lit (cE r)) (XpE 3))))
    (.mul (.mul (.lit 2) (.var 307)) (fourthPowerE (.var 6)))

theorem eval_edgeWnFromSetupE (r l n : Nat)
    (σ : Nat → Nat) (A : Nat → Nat → Nat)
    (h6 : σ 6 = Gs K0u l) (h11 : σ 11 = sOf n) (h307 : σ 307 = l) :
    eval σ A (edgeWnFromSetupE r) = (edgeFamily r).Wn K0u l n := by
  simp only [edgeWnFromSetupE, eval, eval_XpE, eval_fourthPowerE, h6, h11, h307]
  change cE r * (2^sOf n)^4 + Gs K0u l * (cE r*(2^sOf n)^3) +
    (2*l)*(Gs K0u l)^4 =
    cE r * (2^sOf n)^4 + cE r * (Gs K0u l*(2^sOf n)^3) +
    2*l*(Gs K0u l*Gs K0u l*(Gs K0u l*Gs K0u l))
  ring

def edgeZPFromSetupE (r : Nat) : Ex :=
  zPFromComponentsE (.var 307) (fourthPowerE (.var 6)) (edgeWnFromSetupE r)
    (.var 13) (.var 0) (.var 5) (.var 6)

theorem eval_edgeZPFromSetupE (r l n : Nat)
    (σ : Nat → Nat) (A : Nat → Nat → Nat)
    (h0 : σ 0 = n) (h5 : σ 5 = Kb K0u l) (h6 : σ 6 = Gs K0u l)
    (h11 : σ 11 = sOf n) (h307 : σ 307 = l)
    (h13 : σ 13 = (edgeFamily r).mbn K0u l n) :
    eval σ A (edgeZPFromSetupE r) = (edgeFamily r).zP l n := by
  apply NetFamily.eval_zPFromComponentsE_family (edgeFamily r) l n
  · exact h307
  · rw [eval_fourthPowerE]
    change (σ 6)^4 = Gm4 K0u l
    rw [h6]
    unfold Gm4
    ring
  · exact eval_edgeWnFromSetupE r l n σ A h6 h11 h307
  · exact h13
  · exact h0
  · exact h5
  · exact h6
end ECDLP.L72


namespace ECDLP.L72
open Factoring.Aux Ex SB ECDLP.L65
theorem edgeWnFromSetupE_bdd_numeric (r R : Nat)
    (σ : Nat → Nat) (A : Nat → Nat → Nat)
    (hpos : 1 ≤ σ 6) (h4 : (σ 6)^4 ≤ R)
    (hv : eval σ A (edgeWnFromSetupE r) ≤ R) :
    Bdd R σ A (edgeWnFromSetupE r) := by
  have hsum : cE r*(2^σ 11)^4 + σ 6*(cE r*(2^σ 11)^3) +
      (2*σ 307)*(σ 6)^4 ≤ R := by
    simpa only [edgeWnFromSetupE, eval, eval_XpE, eval_fourthPowerE] using hv
  have hU : cE r*(2^σ 11)^4 ≤ R := by omega
  have hS : cE r*(2^σ 11)^3 ≤ R :=
    (Nat.mul_le_mul_left _ (Nat.pow_le_pow_right Nat.one_le_two_pow
      (by decide : 3 ≤ 4))).trans hU
  have hC : cE r ≤ R := (Nat.le_mul_of_pos_right _ (by positivity)).trans hU
  have hR : 2 ≤ R := by unfold cE at hC; omega
  have hg : σ 6 ≤ R := (Nat.le_self_pow (by decide) _).trans h4
  have ht : (2*σ 307)*(σ 6)^4 ≤ R := by omega
  have hp4 : 0 < (σ 6)^4 := pow_pos (by omega) _
  have he2 : 2*σ 307 ≤ R :=
    (Nat.le_mul_of_pos_right _ hp4).trans ht
  have he : σ 307 ≤ R := by omega
  have bu : Bdd R σ A (.mul (.lit (cE r)) (XpE 4)) :=
    scaled_pow2_bdd (cE r) 4 11 20 R σ A (by decide) (by unfold cE; omega) hR hU
  have bs : Bdd R σ A (.mul (.lit (cE r)) (XpE 3)) :=
    scaled_pow2_bdd (cE r) 3 11 20 R σ A (by decide) (by unfold cE; omega) hR hS
  have bg4 : Bdd R σ A (fourthPowerE (.var 6)) :=
    fourthPowerE_bdd (.var 6) R σ A (B_var hg) h4
  have bgs : Bdd R σ A (.mul (.var 6) (.mul (.lit (cE r)) (XpE 3))) :=
    B_mul (B_var hg) bs (by simp only [eval, eval_XpE]; omega)
  have be2 : Bdd R σ A (.mul (.lit 2) (.var 307)) :=
    B_mul (B_lit hR) (B_var he) he2
  have bt : Bdd R σ A (.mul (.mul (.lit 2) (.var 307)) (fourthPowerE (.var 6))) :=
    B_mul be2 bg4 (by simpa only [eval, eval_fourthPowerE] using ht)
  have bus : Bdd R σ A
      (.add (.mul (.lit (cE r)) (XpE 4))
        (.mul (.var 6) (.mul (.lit (cE r)) (XpE 3)))) :=
    B_add bu bgs (by simp only [eval, eval_XpE]; omega)
  exact B_add bus bt hv
end ECDLP.L72


namespace ECDLP.L72
open Factoring.Aux Ex
theorem edgeZPFromSetupE_dp (r : Nat) : dp (edgeZPFromSetupE r) ≤ 100 := by
  simp only [edgeZPFromSetupE, zPFromComponentsE, edgeWnFromSetupE,
    fourthPowerE, XpE, log2E, pow2, dp]
  omega
end ECDLP.L72

namespace TensorBoundaryBounds
open Factoring.Aux Ex ECDLP.L60 ECDLP.L65 ECDLP.L72
theorem edgeZPFromSetupE_bdd_uniform (n r L : Nat) (hr : r ≤ n) (hL : L ≤ 10*n)
    (σ : Nat → Nat) (A : Nat → Nat → Nat)
    (h0 : σ 0 = L) (h5 : σ 5 = Kb K0u (ellOf L))
    (h6 : σ 6 = Gs K0u (ellOf L)) (h11 : σ 11 = sOf L)
    (h13 : σ 13 = (edgeFamily r).mbn K0u (ellOf L) L) (h307 : σ 307 = ellOf L) :
    let J := 3*(48+10*n)^8
    let W := 10000000*(n+1)*(40*n+4)*(1+J)+20*n*J^4
    let M := 20*n+40*n*J^4*(W+1)+9
    let R := W+J^4+M+10*n+64
    Bdd (8192*(R+1)^3) σ A (edgeZPFromSetupE r) := by
  let J := 3*(48+10*n)^8
  let W := 10000000*(n+1)*(40*n+4)*(1+J)+20*n*J^4
  let M := 20*n+40*n*J^4*(W+1)+9
  let R := W+J^4+M+10*n+64
  obtain ⟨hell, hG, hW, _⟩ := edge_chain_uniform_parameters n r L hr hL
  change Gs K0u (ellOf L) ≤ J at hG
  change (edgeFamily r).Wn K0u (ellOf L) L ≤ W at hW
  have hM : (edgeFamily r).mbn K0u (ellOf L) L ≤ M :=
    edge_chain_mbn_uniform n r L hr hL
  have hK : Kb K0u (ellOf L) ≤ J := (K_le_G _).trans hG
  have hJ4 : J ≤ J^4 := Nat.le_self_pow (by decide) _
  have hJR : J ≤ R := hJ4.trans (by dsimp only [R]; omega)
  have hg : σ 6 ≤ R := by rw [h6]; exact hG.trans hJR
  have hg4 : (σ 6)^4 ≤ R := by
    rw [h6]
    exact (Nat.pow_le_pow_left hG 4).trans (by dsimp only [R]; omega)
  have hpos : 1 ≤ σ 6 := by
    rw [h6]
    have hp : 1 ≤ Kb K0u (ellOf L) := by
      have h48 := Kb48_ge48 (ellOf L)
      omega
    exact hp.trans (K_le_G _)
  have bw : Bdd R σ A (edgeWnFromSetupE r) :=
    edgeWnFromSetupE_bdd_numeric r R σ A hpos hg4 (by
      rw [eval_edgeWnFromSetupE r (ellOf L) L σ A h6 h11 h307]
      exact hW.trans (by dsimp only [R]; omega))
  have b4 : Bdd R σ A (fourthPowerE (.var 6)) :=
    fourthPowerE_bdd (.var 6) R σ A (SB.B_var hg) hg4
  apply zPFromComponentsE_bdd _ _ _ _ _ _ _ R σ A
  · apply SB.B_var; rw [h307]; exact hell.trans (by dsimp only [R]; omega)
  · exact b4
  · exact bw
  · apply SB.B_var; rw [h13]; exact hM.trans (by dsimp only [R]; omega)
  · apply SB.B_var; rw [h0]; exact hL.trans (by dsimp only [R]; omega)
  · apply SB.B_var; rw [h5]; exact hK.trans hJR
  · exact SB.B_var hg

theorem edgeZPFromSetupE_cost_uniform (n r L : Nat) (hr : r ≤ n) (hL : L ≤ 10*n)
    (σ : Nat → Nat) (A : Nat → Nat → Nat)
    (h0 : σ 0 = L) (h5 : σ 5 = Kb K0u (ellOf L))
    (h6 : σ 6 = Gs K0u (ellOf L)) (h11 : σ 11 = sOf L)
    (h13 : σ 13 = (edgeFamily r).mbn K0u (ellOf L) L) (h307 : σ 307 = ellOf L) :
    let J := 3*(48+10*n)^8
    let W := 10000000*(n+1)*(40*n+4)*(1+J)+20*n*J^4
    let M := 20*n+40*n*J^4*(W+1)+9
    let R := W+J^4+M+10*n+64
    cost σ A (edgeZPFromSetupE r) ≤ (64*(8192*(R+1)^3+1)^3)^100 := by
  have hb := edgeZPFromSetupE_bdd_uniform n r L hr hL σ A h0 h5 h6 h11 h13 h307
  exact (cost_le_of_Bdd A (edgeZPFromSetupE r) σ hb).trans
    (Nat.pow_le_pow_right (by positivity) (edgeZPFromSetupE_dp r))
end TensorBoundaryBounds


namespace ECDLP.L72
open Factoring.Aux Ex ECDLP.L60 ECDLP.L65
/-- Compute mbn once before evaluating the original zP expression. -/
def edgeZPSharedE (r l : Nat) : Ex :=
  .lett 13 (mbnE K0u l 0 12 13) (edgeZPFromSetupE r)

theorem eval_edgeZPSharedE (r l n : Nat)
    (σ : Nat → Nat) (A : Nat → Nat → Nat)
    (h0 : σ 0 = n) (h5 : σ 5 = Kb K0u l) (h6 : σ 6 = Gs K0u l)
    (h11 : σ 11 = sOf n) (h307 : σ 307 = l)
    (h12 : σ 12 = (edgeFamily r).Ltop (Kb K0u l) (Gs K0u l) n) :
    eval σ A (edgeZPSharedE r l) = (edgeFamily r).zP l n := by
  have hm := NetFamily.eval_mbnE_family (edgeFamily r) K0u l n 0 12 13 σ A
    (by decide) h0 h12
  rw [edgeZPSharedE, eval_lett, hm]
  apply eval_edgeZPFromSetupE r l n
  · simpa only [Function.update_of_ne (by decide : 0 ≠ 13)] using h0
  · simpa only [Function.update_of_ne (by decide : 5 ≠ 13)] using h5
  · simpa only [Function.update_of_ne (by decide : 6 ≠ 13)] using h6
  · simpa only [Function.update_of_ne (by decide : 11 ≠ 13)] using h11
  · simpa only [Function.update_of_ne (by decide : 307 ≠ 13)] using h307
  · exact Function.update_self _ _ _
end ECDLP.L72

namespace TensorBoundaryBounds
open Factoring.Aux Ex ECDLP.L60 ECDLP.L65 ECDLP.L72
theorem edgeZPSharedE_cost_uniform (n r L : Nat) (hr : r ≤ n) (hL : L ≤ 10*n)
    (σ : Nat → Nat) (A : Nat → Nat → Nat)
    (h0 : σ 0 = L) (h5 : σ 5 = Kb K0u (ellOf L))
    (h6 : σ 6 = Gs K0u (ellOf L)) (h11 : σ 11 = sOf L)
    (h307 : σ 307 = ellOf L)
    (h12 : σ 12 = (edgeFamily r).Ltop (Kb K0u (ellOf L)) (Gs K0u (ellOf L)) L) :
    let J := 3*(48+10*n)^8
    let W := 10000000*(n+1)*(40*n+4)*(1+J)+20*n*J^4
    let M := 20*n+40*n*J^4*(W+1)+9
    let R := W+J^4+M+10*n+64
    let U := 10*n*(2000*(J+W+1)^6+7*W+82+(W+1)*(4*J^4+6)+4*(10*n)*J^4*(W+1))+1
    cost σ A (edgeZPSharedE r (ellOf L)) ≤
      U+12*M+100*n+110+(64*(8192*(R+1)^3+1)^3)^100 := by
  let τ := Function.update σ 13 ((edgeFamily r).mbn K0u (ellOf L) L)
  have ht : ∀ i, i ≠ 13 → τ i = σ i := by
    intro i hi
    dsimp only [τ]
    rw [Function.update_of_ne hi]
  have hm := NetFamily.eval_mbnE_family (edgeFamily r) K0u (ellOf L) L 0 12 13 σ A
    (by decide) h0 h12
  have hc := edgeZPFromSetupE_cost_uniform n r L hr hL τ A
    ((ht 0 (by decide)).trans h0) ((ht 5 (by decide)).trans h5)
    ((ht 6 (by decide)).trans h6) ((ht 11 (by decide)).trans h11)
    (Function.update_self _ _ _) ((ht 307 (by decide)).trans h307)
  have hb := edge_mbnE_cost_uniform n r L 0 12 13 hr hL σ A (by decide) h0 h12
  rw [edgeZPSharedE, cost, hm]
  dsimp only at hc hb ⊢
  change cost σ A (mbnE K0u (ellOf L) 0 12 13)+cost τ A (edgeZPFromSetupE r)+12 ≤ _
  omega
end TensorBoundaryBounds
