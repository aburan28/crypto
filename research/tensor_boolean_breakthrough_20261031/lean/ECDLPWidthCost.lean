import ECDLPChainCompiled
import ECDLP.L72_Width
namespace Factoring.Aux.Ex
open SB
/-- Numeric envelope for the existing top-width arithmetic over arbitrary components. -/
theorem width_fraction_bdd (k g q u w : Ex) (R : Nat) (σ : Nat → Nat)
    (A : Nat → Nat → Nat) (hk : Bdd R σ A k) (hg : Bdd R σ A g)
    (hq : Bdd R σ A q) (hu : Bdd R σ A u) (hw : Bdd R σ A w) :
    Bdd (3*(R+1)^2) σ A (.div (.add (.mul k u) (.mul g (.add (.div u g) w))) q) := by
  let V := 3*(R+1)^2
  have hRV : R ≤ V := by dsimp [V]; nlinarith
  have h2RV : 2*R ≤ V := by dsimp [V]; nlinarith
  have h3RV : 3*R^2 ≤ V := by dsimp [V]; nlinarith
  have ek := eval_le_of_Bdd A k σ hk
  have eg := eval_le_of_Bdd A g σ hg
  have eu := eval_le_of_Bdd A u σ hu
  have ew := eval_le_of_Bdd A w σ hw
  have ed : eval σ A u / eval σ A g ≤ R := (Nat.div_le_self _ _).trans eu
  have ea : eval σ A u / eval σ A g + eval σ A w ≤ 2*R := by omega
  have ep : eval σ A k * eval σ A u ≤ R^2 := by
    simpa only [pow_two] using Nat.mul_le_mul ek eu
  have eq : eval σ A g * (eval σ A u / eval σ A g + eval σ A w) ≤ 2*R^2 := calc
    _ ≤ R*(2*R) := Nat.mul_le_mul eg ea
    _ = _ := by ring
  have lift : ∀ e, Bdd R σ A e → Bdd V σ A e := fun e h => UCost.Bdd_mono hRV A e σ h
  apply B_div _ (lift q hq)
  apply B_add
  · exact B_mul (lift k hk) (lift u hu) (ep.trans (by omega))
  · apply B_mul (lift g hg)
    · exact B_add (B_div (lift u hu) (lift g hg)) (lift w hw) (ea.trans h2RV)
    · change eval σ A g * (eval σ A u / eval σ A g + eval σ A w) ≤ V
      exact eq.trans (by omega)
  · change eval σ A k*eval σ A u+eval σ A g*(eval σ A u/eval σ A g+eval σ A w) ≤ V
    omega
end Factoring.Aux.Ex

namespace ECDLP.L72
open Factoring.Aux Ex SB ECDLP.L65
/-- Bound the actual top-width expression by its numeric inputs, without EdgeReq. -/
theorem edgeL0v_bdd_numeric (r R : Nat) (σ : Nat → Nat) (A : Nat → Nat → Nat)
    (h5 : σ 5 ≤ R) (h6 : σ 6 ≤ R) (h7 : σ 7 ≤ R)
    (hU : Uc r*(2^σ 11)^4 ≤ R) (hW : Wcn r*(2^σ 11)^3 ≤ R) :
    Bdd (3*(R+1)^2) σ A (edgeL0v r) := by
  have hc4 : 4 ≤ Uc r := by unfold Uc; omega
  have hc1 : 1 ≤ Wcn r := by unfold Wcn; omega
  have hUc : Uc r ≤ R := (Nat.le_mul_of_pos_right _ (by positivity)).trans hU
  have hWc : Wcn r ≤ R := (Nat.le_mul_of_pos_right _ (by positivity)).trans hW
  have hp4 : (2^σ 11)^4 ≤ R := (Nat.le_mul_of_pos_left _ (by omega)).trans hU
  have hp3 : (2^σ 11)^3 ≤ R := (Nat.le_mul_of_pos_left _ (by omega)).trans hW
  have hsX : σ 11 ≤ (2^σ 11)^4 :=
    (Nat.lt_two_pow_self.le).trans (Nat.le_self_pow (by norm_num) _)
  have hs4 : 4*σ 11 ≤ R :=
    (Nat.mul_le_mul_left 4 hsX).trans ((Nat.mul_le_mul_right _ hc4).trans hU)
  have powB : ∀ c : Nat, c ≤ 4 → (2^σ 11)^c ≤ R → Bdd R σ A (XpE c) := by
    intro c hc hp
    apply B_pow2
    · exact B_mul (B_lit (by omega)) (B_var (by omega)) (by simpa only [Ex.eval] using (Nat.mul_le_mul_right (σ 11) hc).trans hs4)
    · omega
    · simpa only [Ex.eval, ← pow_mul, Nat.mul_comm] using hp
  have hu : Bdd R σ A (edgeU r) :=
    B_mul (B_lit hUc) (powB 4 (by omega) hp4) (by simpa only [Ex.eval, eval_XpE] using hU)
  have hw : Bdd R σ A (edgeW r) :=
    B_mul (B_lit hWc) (powB 3 (by omega) hp3) (by simpa only [Ex.eval, eval_XpE] using hW)
  exact width_fraction_bdd _ _ _ _ _ R σ A (B_var h5) (B_var h6) (B_var h7) hu hw
end ECDLP.L72

namespace TensorBoundaryBounds
open Factoring.Aux Ex ECDLP.L60 ECDLP.L65 ECDLP.L72
/-- Uniform numeric intermediate bound for the original top-width expression. -/
theorem edgeL0v_bdd_uniform (n r L : Nat) (hr : r ≤ n) (hL : L ≤ 10*n)
    (σ : Nat → Nat) (A : Nat → Nat → Nat)
    (h5 : σ 5 = Kb K0u (ellOf L)) (h6 : σ 6 = Gs K0u (ellOf L))
    (h7 : σ 7 = (Kb K0u (ellOf L))^3) (h11 : σ 11 = sOf L) :
    let J := 3*(48+10*n)^8
    let R := (J+1)^3+2000000*(n+1)*(40*n+4)+4*(40*n+4)+4
    Bdd (3*(R+1)^2) σ A (edgeL0v r) := by
  let J := 3*(48+10*n)^8
  let X := 40*n+4
  let C := 2000000*(n+1)
  let R := (J+1)^3+C*X+4*X+4
  obtain ⟨_, hG, _, _⟩ := edge_chain_uniform_parameters n r L hr hL
  have hK : Kb K0u (ellOf L) ≤ J := (K_le_G _).trans hG
  have hJP : J ≤ (J+1)^3 := (Nat.le_succ J).trans (Nat.le_self_pow (by norm_num) _)
  have hJR : J ≤ R := hJP.trans (by dsimp only [R]; omega)
  have hK3 : (Kb K0u (ellOf L))^3 ≤ (J+1)^3 :=
    Nat.pow_le_pow_left (by omega) 3
  have hX4 : Xs L^4 ≤ X := (Xs_X4_le L).trans (by dsimp only [X]; omega)
  have hX3 : Xs L^3 ≤ X :=
    (Nat.pow_le_pow_right (Xs_pos L) (by decide : 3 ≤ 4)).trans hX4
  have hUc : Uc r ≤ C := by dsimp only [Uc, C]; omega
  have hWc : Wcn r ≤ C := by dsimp only [Wcn, C]; omega
  have hUX : Uc r*Xs L^4 ≤ R :=
    (Nat.mul_le_mul hUc hX4).trans (by dsimp only [R]; omega)
  have hWX : Wcn r*Xs L^3 ≤ R :=
    (Nat.mul_le_mul hWc hX3).trans (by dsimp only [R]; omega)
  apply edgeL0v_bdd_numeric r R σ A
  · rw [h5]; exact hK.trans hJR
  · rw [h6]; exact hG.trans hJR
  · rw [h7]; exact hK3.trans (by dsimp only [R]; omega)
  · simpa only [h11, Xs] using hUX
  · simpa only [h11, Xs] using hWX

/-- Fixed-degree source-cost envelope for actual top width, with parameters loaded. -/
theorem edgeL0v_cost_uniform (n r L : Nat) (hr : r ≤ n) (hL : L ≤ 10*n)
    (σ : Nat → Nat) (A : Nat → Nat → Nat)
    (h5 : σ 5 = Kb K0u (ellOf L)) (h6 : σ 6 = Gs K0u (ellOf L))
    (h7 : σ 7 = (Kb K0u (ellOf L))^3) (h11 : σ 11 = sOf L) :
    let J := 3*(48+10*n)^8
    let R := (J+1)^3+2000000*(n+1)*(40*n+4)+4*(40*n+4)+4
    cost σ A (edgeL0v r) ≤ (64*(3*(R+1)^2+1)^3)^100 := by
  have hb := edgeL0v_bdd_uniform n r L hr hL σ A h5 h6 h7 h11
  exact (cost_le_of_Bdd A (edgeL0v r) σ hb).trans
    (Nat.pow_le_pow_right (by positivity) (edgeL0v_dp r))
end TensorBoundaryBounds
