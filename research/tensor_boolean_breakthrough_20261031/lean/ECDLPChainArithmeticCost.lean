import ECDLPChainArithmetic
namespace Factoring.Aux
open Ex
/-- Exact cost of the brute-force exponent expression with any log block. -/
theorem eBrE_cost_exact (K vL vM : Nat) (σ : Nat → Nat) (A : Nat → Nat → Nat)
    (logarithm : Ex) :
    let τ := Function.update σ 0 (σ vM+K+64)
    cost σ A (eBrE K vL vM logarithm) = cost τ A logarithm +
      213+K^2*(2*σ vL+6)+2*K+14*(eval τ A logarithm+1) := by
  simp only [eBrE, cost, Ex.eval]
  ring

/-- Exact cost of the polynomial exponent expression with any log block. -/
theorem ePolyLE_cost_exact (P : LP) (vM : Nat) (σ : Nat → Nat)
    (A : Nat → Nat → Nat) (logarithm : Ex) :
    let τ := Function.update σ 0 (σ P.vl+σ vM+P.K+P.G+64)
    cost σ A (ePolyLE P vM logarithm) = cost τ A logarithm +
      217+2*(σ vM+P.K+P.G)+(eval τ A logarithm+1)*(2*P.G^4+24) := by
  simp only [ePolyLE, cost, Ex.eval]
  ring
end Factoring.Aux

namespace Factoring.Aux
open Ex
/-- Exact level-expression cost with the chosen logarithm's actual cost and value. -/
theorem eLevE_cost_exact (P : LP) (vM : Nat) (σ : Nat → Nat)
    (A : Nat → Nat → Nat) (logarithm : Ex) :
    let τ := Function.update σ 0 (σ P.vl+σ vM+P.K+P.G+64)
    cost σ A (eLevE P vM logarithm) =
      cost σ A (LevelEx.LnE P)+cost τ A logarithm+409+
      16*P.G+2*σ vM+7*σ P.vl+(6*σ P.vl+12)*P.G^3+
      (20*σ P.vl+6)*P.G^2+(2*P.G/P.K)*(2*σ P.vl*P.G^3+6)+
      34*tB (σ P.vl)+4*P.K*Lnext P.K P.G (σ P.vl)+8*P.K+
      (eval τ A logarithm+1)*(4*P.G^4+42) := by
  have hn := LevelEx.eval_LnE (P := P) (A := A) (lam := σ P.vl) (σ := σ) rfl
  have ht := eval_tBE (vl := P.vl) (A := A) (lam := σ P.vl) (σ' := σ) rfl
  rw [eLevE]
  simp only [cost, Ex.eval, hn, ht, ePolyLE_cost_exact]
  simp only [ePolyLE, Ex.eval, tBE, cost, tB]
  ring
end Factoring.Aux



namespace Factoring.Aux
open Ex
/-- Polynomial cost of the base exponent, without assuming an adequate log budget. -/
theorem eBrE_cost_polynomial (K vL vM budget R : Nat) (σ : Nat → Nat)
    (A : Nat → Nat → Nat) (hK : K ≤ R) (hL : σ vL ≤ R) (hM : σ vM ≤ R) :
    cost σ A (eBrE K vL vM (log2BudgetE budget)) ≤
      (64*(8*R+131)^3)^dp log2E+1200*(R+1)^6+8 := by
  let S := R+1
  let τ := Function.update σ 0 (σ vM+K+64)
  have hS : 1 ≤ S := by dsimp [S]; omega
  have harg : τ 0 ≤ 4*R+64 := by simp only [τ, Function.update_self]; omega
  have hc := log2BudgetE_cost_polynomial budget R τ A harg
  have hz : eval τ A (log2BudgetE budget)+1 ≤ 69*S := by
    have h := eval_log2BudgetE_le_input budget τ A
    dsimp only [S]
    omega
  have hk2 : K^2 ≤ S^2 := Nat.pow_le_pow_left (by dsimp [S]; omega) 2
  have hl : 2*σ vL+6 ≤ 8*S := by dsimp [S]; omega
  have hprod : K^2*(2*σ vL+6) ≤ 8*S^6 := calc
    _ ≤ S^2*(8*S) := Nat.mul_le_mul hk2 hl
    _ = 8*S^3 := by ring
    _ ≤ 8*S^6 := Nat.mul_le_mul_left 8 (Nat.pow_le_pow_right hS (by decide : 3 ≤ 6))
  have hS6 : S ≤ S^6 := Nat.le_self_pow (by decide : 6 ≠ 0) S
  have hone : 1 ≤ S^6 := Nat.one_le_pow 6 S hS
  have hKS : K ≤ S := by dsimp [S]; omega
  have hk : 2*K ≤ 2*S^6 := Nat.mul_le_mul_left 2 (hKS.trans hS6)
  have hz' : 14*(eval τ A (log2BudgetE budget)+1) ≤ 966*S^6 := by omega
  rw [eBrE_cost_exact]
  change cost τ A (log2BudgetE budget)+213+K^2*(2*σ vL+6)+2*K+
      14*(eval τ A (log2BudgetE budget)+1) ≤
    (64*(8*R+131)^3)^dp log2E+1200*S^6+8
  omega
end Factoring.Aux

namespace Factoring.Aux
open Ex
/-- Polynomial source cost of one level, using the existing child-size bound. -/
theorem eLevE_cost_polynomial (P : LP) (vM budget R : Nat) (σ : Nat → Nat)
    (A : Nat → Nat → Nat) (hK : P.K ≤ R) (hG : P.G ≤ R)
    (hL : σ P.vl ≤ R) (hM : σ vM ≤ R) (hN : Lnext P.K P.G (σ P.vl) ≤ R) :
    cost σ A (eLevE P vM (log2BudgetE budget)) ≤
      (64*(8*R+131)^3)^dp log2E+6000*(R+1)^6+8 := by
  let S := R+1
  let τ := Function.update σ 0 (σ P.vl+σ vM+P.K+P.G+64)
  have hS : 1 ≤ S := by dsimp [S]; omega
  have hK' : P.K ≤ S := by dsimp [S]; omega
  have hG' : P.G ≤ S := by dsimp [S]; omega
  have hL' : σ P.vl ≤ S := by dsimp [S]; omega
  have hN' : Lnext P.K P.G (σ P.vl) ≤ S := by dsimp [S]; omega
  have hp (i j : Nat) (h : i ≤ j) : S^i ≤ S^j := Nat.pow_le_pow_right hS h
  have hone (i : Nat) : 1 ≤ S^i := Nat.one_le_pow i S hS
  have hs6 : S ≤ S^6 := Nat.le_self_pow (by decide : 6 ≠ 0) S
  have hg2 : P.G^2 ≤ S^2 := Nat.pow_le_pow_left hG' 2
  have hg3 : P.G^3 ≤ S^3 := Nat.pow_le_pow_left hG' 3
  have hg4 : P.G^4 ≤ S^4 := Nat.pow_le_pow_left hG' 4
  have harg : τ 0 ≤ 4*R+64 := by simp only [τ, Function.update_self]; omega
  have hc := log2BudgetE_cost_polynomial budget R τ A harg
  have hz : eval τ A (log2BudgetE budget)+1 ≤ 69*S := by
    have h := eval_log2BudgetE_le_input budget τ A
    dsimp only [S]
    omega
  have ht : tB (σ P.vl) ≤ S := (tB_le _).trans (by dsimp [S]; omega)
  have hcoef3 : 6*σ P.vl+12 ≤ 18*S := by omega
  have hterm3 : (6*σ P.vl+12)*P.G^3 ≤ 18*S^6 := calc
    _ ≤ (18*S)*S^3 := Nat.mul_le_mul hcoef3 hg3
    _ = 18*S^4 := by ring
    _ ≤ 18*S^6 := Nat.mul_le_mul_left _ (hp 4 6 (by decide))
  have hcoef2 : 20*σ P.vl+6 ≤ 26*S := by omega
  have hterm2 : (20*σ P.vl+6)*P.G^2 ≤ 26*S^6 := calc
    _ ≤ (26*S)*S^2 := Nat.mul_le_mul hcoef2 hg2
    _ = 26*S^3 := by ring
    _ ≤ 26*S^6 := Nat.mul_le_mul_left _ (hp 3 6 (by decide))
  have hlg : σ P.vl*P.G^3 ≤ S^4 := calc
    _ ≤ S*S^3 := Nat.mul_le_mul hL' hg3
    _ = _ := by ring
  have hq : 2*P.G/P.K ≤ 2*S :=
    (Nat.div_le_self _ _).trans (Nat.mul_le_mul_left 2 hG')
  have hqcoef : 2*σ P.vl*P.G^3+6 ≤ 8*S^4 := by
    nlinarith only [hlg, hone 4]
  have hqterm : (2*P.G/P.K)*(2*σ P.vl*P.G^3+6) ≤ 16*S^6 := calc
    _ ≤ (2*S)*(8*S^4) := Nat.mul_le_mul hq hqcoef
    _ = 16*S^5 := by ring
    _ ≤ 16*S^6 := Nat.mul_le_mul_left _ (hp 5 6 (by decide))
  have hkn : P.K*Lnext P.K P.G (σ P.vl) ≤ S^2 := calc
    _ ≤ S*S := Nat.mul_le_mul hK' hN'
    _ = S^2 := by ring
  have hkn6 : 4*P.K*Lnext P.K P.G (σ P.vl) ≤ 4*S^6 := by
    have h := hkn.trans (hp 2 6 (by decide))
    nlinarith only [h]
  have hzcoef : 4*P.G^4+42 ≤ 46*S^4 := by nlinarith only [hg4, hone 4]
  have hzterm : (eval τ A (log2BudgetE budget)+1)*(4*P.G^4+42) ≤ 3174*S^6 := calc
    _ ≤ (69*S)*(46*S^4) := Nat.mul_le_mul hz hzcoef
    _ = 3174*S^5 := by ring
    _ ≤ 3174*S^6 := Nat.mul_le_mul_left _ (hp 5 6 (by decide))
  have hn := LnE_cost_polynomial P σ A R hK hG hL
  change cost σ A (LevelEx.LnE P) ≤ 2000*S^6 at hn
  have hg6 := hG'.trans hs6
  have hk6 := hK'.trans hs6
  have hl6 := hL'.trans hs6
  have hm6 : σ vM ≤ S^6 := (show σ vM ≤ S by dsimp [S]; omega).trans hs6
  have ht6 := ht.trans hs6
  have h16 := hone 6
  rw [eLevE_cost_exact]
  change cost σ A (LevelEx.LnE P)+cost τ A (log2BudgetE budget)+409+
      16*P.G+2*σ vM+7*σ P.vl+(6*σ P.vl+12)*P.G^3+
      (20*σ P.vl+6)*P.G^2+(2*P.G/P.K)*(2*σ P.vl*P.G^3+6)+
      34*tB (σ P.vl)+4*P.K*Lnext P.K P.G (σ P.vl)+8*P.K+
      (eval τ A (log2BudgetE budget)+1)*(4*P.G^4+42) ≤
    (64*(8*R+131)^3)^dp log2E+6000*S^6+8
  omega
end Factoring.Aux

namespace Factoring.Aux
open Ex
/-- Additive polynomial source cost of the executing chain for any log budget. -/
theorem chainMaxE_cost_polynomial (K0 W Gm mb budget : Nat) (hK : 48 ≤ K0)
    (A : Nat → Nat → Nat) :
    ∀ (d vL vM b : Nat) (σ : Nat → Nat),
      Kb K0 d ≤ Gm →
      Kb K0 d^2*σ vL+2*d*(Gm*Gm*(Gm*Gm)) ≤ W →
      σ vM = mb → vL < b → vM < b →
      cost σ A (chainMaxE K0 d vL vM b (log2BudgetE budget)) ≤
        (d+1)*((64*(8*(Gm+W+mb)+131)^3)^dp log2E+8000*(Gm+W+mb+1)^6+53)
  | 0, vL, vM, b, σ, hGm, hW, hm, _, _ => by
      have hk : K0 ≤ Gm := hGm
      have hw : K0^2*σ vL ≤ W := by simpa only [Kb, Nat.zero_mul, Nat.mul_zero, Nat.add_zero] using hW
      have hl : σ vL ≤ W :=
        (Nat.le_mul_of_pos_left _ (Nat.pow_pos (by omega : 0 < K0) (n := 2))).trans hw
      have hb := eBrE_cost_polynomial K0 vL vM budget (Gm+W+mb) σ A
        (by omega) (by omega) (by omega)
      have hb' : cost σ A (eBrE K0 vL vM (log2BudgetE budget)) ≤
          (64*(8*(Gm+W+mb)+131)^3)^dp log2E+8000*(Gm+W+mb+1)^6+53 :=
        hb.trans (by omega)
      simpa only [chainMaxE, Nat.zero_add, Nat.one_mul] using hb' 
  | d+1, vL, vM, b, σ, hGm, hW, hm, hL, hM => by
      let R := Gm+W+mb
      let Q := (64*(8*R+131)^3)^dp log2E+8000*(R+1)^6+53
      obtain ⟨hKGm, hchild, hLW, hGGm, hNW⟩ :=
        weighted_chain_step K0 W Gm d (σ vL) hK hGm hW
      let current := eLevE (lpOf K0 d 0 vL) vM (log2BudgetE budget)
      let next := LevelEx.LnE (lpOf K0 d 0 vL)
      let σ1 := Function.update σ b (eval σ A current)
      let σ2 := Function.update σ1 (b+1) (eval σ1 A next)
      have h1L : σ1 vL = σ vL := Function.update_of_ne (by omega : vL ≠ b) _ _
      have hn : eval σ1 A next = Lnext (Kb K0 d) (Gs K0 d) (σ vL) :=
        LevelEx.eval_LnE (P := lpOf K0 d 0 vL) (A := A) (lam := σ vL) h1L
      have h2L : σ2 (b+1) = Lnext (Kb K0 d) (Gs K0 d) (σ vL) := by
        dsimp only [σ2]
        rw [Function.update_self, hn]
      have h2M : σ2 vM = mb := by
        dsimp only [σ2, σ1]
        rw [Function.update_of_ne (by omega : vM ≠ b+1),
          Function.update_of_ne (by omega : vM ≠ b), hm]
      have ih := chainMaxE_cost_polynomial K0 W Gm mb budget hK A d (b+1) vM (b+3) σ2
        hKGm (by simpa only [h2L] using hchild) h2M (by omega) (by omega)
      have hcurrent : cost σ A current ≤ (64*(8*R+131)^3)^dp log2E+6000*(R+1)^6+8 :=
        eLevE_cost_polynomial (lpOf K0 d 0 vL) vM budget R σ A
          (by change Kb K0 d ≤ R; dsimp [R]; omega)
          (by change Gs K0 d ≤ R; dsimp [R]; omega)
          (by change σ vL ≤ R; dsimp [R]; omega)
          (by dsimp [R]; omega)
          (by change Lnext (Kb K0 d) (Gs K0 d) (σ vL) ≤ R; dsimp [R]; omega)
      have hnext : cost σ1 A next ≤ 2000*(R+1)^6 :=
        LnE_cost_polynomial (lpOf K0 d 0 vL) σ1 A R
          (by change Kb K0 d ≤ R; dsimp [R]; omega)
          (by change Gs K0 d ≤ R; dsimp [R]; omega)
          (by change σ1 vL ≤ R; rw [h1L]; dsimp [R]; omega)
      change cost σ A (chainMaxE K0 (d+1) vL vM b (log2BudgetE budget)) ≤ (d+2)*Q
      rw [chainMaxE_step_cost (logarithm := log2BudgetE budget)]
      change cost σ A current+cost σ1 A next+
        cost σ2 A (chainMaxE K0 d (b+1) vM (b+3) (log2BudgetE budget))+45 ≤ (d+2)*Q
      change cost σ2 A (chainMaxE K0 d (b+1) vM (b+3) (log2BudgetE budget)) ≤ (d+1)*Q at ih
      calc
        _ ≤ ((64*(8*R+131)^3)^dp log2E+6000*(R+1)^6+8)+
            2000*(R+1)^6+(d+1)*Q+45 :=
          Nat.add_le_add_right (Nat.add_le_add (Nat.add_le_add hcurrent hnext) ih) 45
        _ = (d+2)*Q := by dsimp only [Q]; ring
end Factoring.Aux

namespace TensorBoundaryBounds
open Factoring.Aux Ex ECDLP.L60 ECDLP.L65
/-- Uniform source cost on loaded family inputs; construction and loading excluded. -/
theorem edge_chainMaxE_cost_uniform (n r L vL vM b : Nat)
    (hr : r ≤ n) (hL : L ≤ 10*n) (hvl : vL < b) (hvm : vM < b)
    (σ : Nat → Nat) (A : Nat → Nat → Nat)
    (hinput : σ vL = (edgeFamily r).Ltop (Kb K0u (ellOf L)) (Gs K0u (ellOf L)) L)
    (hmbinput : σ vM = (edgeFamily r).mbn K0u (ellOf L) L) :
    let J := 3*(48+10*n)^8
    let W := 10000000*(n+1)*(40*n+4)*(1+J)+20*n*J^4
    let R := J+W+(20*n+40*n*J^4*(W+1)+9)
    cost σ A (chainMaxE K0u (ellOf L) vL vM b (log2BudgetE (380+66*(n+1)))) ≤
      (10*n+1)*((64*(8*R+131)^3)^dp log2E+8000*(R+1)^6+53) := by
  let J := 3*(48+10*n)^8
  let W := 10000000*(n+1)*(40*n+4)*(1+J)+20*n*J^4
  let mb := (edgeFamily r).mbn K0u (ellOf L) L
  obtain ⟨hd, hG, _, hi⟩ := edge_chain_uniform_parameters n r L hr hL
  have hmb := edge_chain_mbn_uniform n r L hr hL
  have hc := chainMaxE_cost_polynomial K0u W J mb (380+66*(n+1)) (by decide) A
    (ellOf L) vL vM b σ ((K_le_G _).trans hG)
    (by simpa only [hinput] using hi) hmbinput hvl hvm
  exact hc.trans (by dsimp only [mb, J, W] at *; gcongr)
end TensorBoundaryBounds
