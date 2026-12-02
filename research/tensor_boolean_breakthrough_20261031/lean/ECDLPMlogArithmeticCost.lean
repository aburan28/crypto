import ECDLPExponentPolynomialCost
import FactoringAux.EngineCostDeep
import FactoringAux.EngineDpLevel
import FactoringAux.EngineCostRate
import FactoringAux.EngineCostMain

/-! Actual source arithmetic for the existing recursive multiplier expression.
Reuses eval/cost and the existing weighted family invariant. Input construction,
constant generation and bit-machine execution are excluded. Generic Factoring.Aux
laws are upstream candidates; the final theorem instantiates every bounded
edge-family schedule candidate without an accepted-stage assumption. -/

namespace Factoring.Aux
open Ex

theorem LnE_cost_exact (P : LP) (σ : Nat → Nat) (A : Nat → Nat → Nat) :
    cost σ A (LevelEx.LnE P) =
      110+σ P.vl*(108*P.G^3+132*P.G^4+18)+216*P.G^4+
      ((12*P.G^3*σ P.vl+11*P.G^4*σ P.vl+24*P.G^4)/12)*(9*P.K+6) := by
  simp only [LevelEx.LnE, cost, eval]
  ring

theorem LnE_cost_polynomial (P : LP) (σ : Nat → Nat) (A : Nat → Nat → Nat) (R : Nat)
    (hK : P.K ≤ R) (hG : P.G ≤ R) (hL : σ P.vl ≤ R) :
    cost σ A (LevelEx.LnE P) ≤ 2000*(R+1)^6 := by
  let S := R+1
  have hS : 1 ≤ S := by dsimp [S]; omega
  have hK' : P.K ≤ S := by dsimp [S]; omega
  have hL' : σ P.vl ≤ S := by dsimp [S]; omega
  have hp (i j : Nat) (h : i ≤ j) : S^i ≤ S^j := Nat.pow_le_pow_right hS h
  have hone : 1 ≤ S^4 := Nat.one_le_pow _ _ hS
  have hG3 : P.G^3 ≤ S^4 :=
    (Nat.pow_le_pow_left (by dsimp [S]; omega : P.G ≤ S) 3).trans (hp 3 4 (by decide))
  have hG4 : P.G^4 ≤ S^4 := Nat.pow_le_pow_left (by dsimp [S]; omega) 4
  have hnum : 12*P.G^3*σ P.vl+11*P.G^4*σ P.vl+24*P.G^4 ≤ 47*S^5 := by
    calc
      _ ≤ 12*S^4*S+11*S^4*S+24*S^5 :=
        Nat.add_le_add
          (Nat.add_le_add (Nat.mul_le_mul (Nat.mul_le_mul_left 12 hG3) hL')
            (Nat.mul_le_mul (Nat.mul_le_mul_left 11 hG4) hL'))
          (Nat.mul_le_mul_left 24 (hG4.trans (hp 4 5 (by decide))))
      _ = _ := by ring
  have hq := (Nat.div_le_self (12*P.G^3*σ P.vl+11*P.G^4*σ P.vl+24*P.G^4) 12).trans hnum
  have hkcoef : 9*P.K+6 ≤ 15*S := by omega
  have hqterm :
      ((12*P.G^3*σ P.vl+11*P.G^4*σ P.vl+24*P.G^4)/12)*(9*P.K+6) ≤ 705*S^6 := by
    calc
      _ ≤ (47*S^5)*(15*S) := Nat.mul_le_mul hq hkcoef
      _ = _ := by ring
  have hcoef : 108*P.G^3+132*P.G^4+18 ≤ 258*S^4 := by omega
  have hterm : σ P.vl*(108*P.G^3+132*P.G^4+18) ≤ 258*S^6 := by
    calc
      _ ≤ S*(258*S^4) := Nat.mul_le_mul hL' hcoef
      _ = 258*S^5 := by ring
      _ ≤ 258*S^6 := Nat.mul_le_mul_left _ (hp 5 6 (by decide))
  have hG6 := hG4.trans (hp 4 6 (by decide))
  have hone6 : 1 ≤ S^6 := Nat.one_le_pow _ _ hS
  rw [LnE_cost_exact]
  change _ ≤ 2000*S^6
  omega

/-- Transport the existing weighted size invariant to one recursive child. -/
theorem weighted_chain_step (K0 W Gm d L : Nat) (hK : 48 ≤ K0)
    (hGm : Kb K0 (d+1) ≤ Gm)
    (hW : Kb K0 (d+1)^2*L+2*(d+1)*(Gm*Gm*(Gm*Gm)) ≤ W) :
    Kb K0 d ≤ Gm ∧
    Kb K0 d^2*Lnext (Kb K0 d) (Gs K0 d) L+2*d*(Gm*Gm*(Gm*Gm)) ≤ W ∧
    L ≤ W ∧ Gs K0 d ≤ Gm ∧ Lnext (Kb K0 d) (Gs K0 d) L ≤ W := by
  let K := Kb K0 d
  let G := Gs K0 d
  have hKG : K ≤ G := K_le_G K
  have hKd : K0 ≤ K := Kb_mono K0 (by omega) (Nat.zero_le d)
  have hG0 : 0 < G := by omega
  have hGGm : G ≤ Gm := le_trans (show G ≤ Kb K0 (d+1) by
    show G ≤ G*G; exact Nat.le_mul_of_pos_left _ hG0) hGm
  have hKGm : K ≤ Gm := hKG.trans hGGm
  have hG4 : G*G*(G*G) ≤ Gm*Gm*(Gm*Gm) :=
    Nat.mul_le_mul (Nat.mul_le_mul hGGm hGGm) (Nat.mul_le_mul hGGm hGGm)
  have eN : Kb K0 (d+1)^2*L = G*G*(G*G)*L := by
    change (G*G)^2*L = _; ring
  have eBudget : 2*(d+1)*(Gm*Gm*(Gm*Gm)) =
      2*d*(Gm*Gm*(Gm*Gm))+2*(Gm*Gm*(Gm*Gm)) := by ring
  rw [eN, eBudget] at hW
  have hs := N_step K G L (by omega) hKG
  have hchild : K^2*Lnext K G L+2*d*(Gm*Gm*(Gm*Gm)) ≤ W := by omega
  have hLN : L ≤ G*G*(G*G)*L := Nat.le_mul_of_pos_left _
    (Nat.mul_pos (Nat.mul_pos hG0 hG0) (Nat.mul_pos hG0 hG0))
  have hLW : L ≤ W := by omega
  have hnext : Lnext K G L ≤ K^2*Lnext K G L :=
    Nat.le_mul_of_pos_left _ (Nat.pow_pos (by omega : 0 < K))
  exact ⟨hKGm, hchild, hLW, hGGm, by change Lnext K G L ≤ W; omega⟩

/-- The weighted invariant holds along every prefix of the original size recurrence. -/
theorem weighted_chain_iter (K0 W Gm d L : Nat) (hK : 48 ≤ K0)
    (hGm : Kb K0 d ≤ Gm)
    (hW : Kb K0 d^2*L+2*d*(Gm*Gm*(Gm*Gm)) ≤ W) :
    ∀ j, j ≤ d →
      Kb K0 (d-j)^2 *
          iterF (fun k y => Lnext (Kb K0 (d-k-1)) (Gs K0 (d-k-1)) y) L j +
        2*(d-j)*(Gm*Gm*(Gm*Gm)) ≤ W := by
  intro j
  induction j with
  | zero => intro _; simpa only [Nat.sub_zero, iterF] using hW
  | succ j ih =>
      intro hj
      have hp := ih (by omega : j ≤ d)
      have he : d-j = (d-(j+1))+1 := by omega
      have hlevel : Kb K0 (d-j) ≤ Gm :=
        (Kb_mono K0 (by omega) (Nat.sub_le d j)).trans hGm
      rw [he] at hp hlevel
      have hs := weighted_chain_step K0 W Gm (d-(j+1))
        (iterF (fun k y => Lnext (Kb K0 (d-k-1)) (Gs K0 (d-k-1)) y) L j)
        hK hlevel hp
      have hd : d-j-1 = d-(j+1) := by omega
      simpa only [iterF, hd] using hs.2.1

/-- Every original recursive logarithm argument obeys the same numeric envelope. -/
theorem weighted_chain_log_argument (K0 W Gm d L mb j : Nat)
    (hK : 48 ≤ K0) (hG : Gs K0 d ≤ Gm)
    (hW : Kb K0 d^2*L+2*d*(Gm*Gm*(Gm*Gm)) ≤ W) (hj : j ≤ d) :
    iterF (fun k y => Lnext (Kb K0 (d-k-1)) (Gs K0 (d-k-1)) y) L j +
      mb+Kb K0 (d-j-1)+Gs K0 (d-j-1)+64 ≤ W+mb+2*Gm+64 := by
  have htop : Kb K0 d ≤ Gm := (K_le_G (Kb K0 d)).trans hG
  have hi := weighted_chain_iter K0 W Gm d L hK htop hW j hj
  have hk : K0 ≤ Kb K0 (d-j) := Kb_mono K0 (by omega) (Nat.zero_le _)
  have hl := Nat.le_mul_of_pos_left
    (iterF (fun k y => Lnext (Kb K0 (d-k-1)) (Gs K0 (d-k-1)) y) L j)
    (Nat.pow_pos (by omega : 0 < Kb K0 (d-j)) (n := 2))
  have hg : Gs K0 (d-j-1) ≤ Gm :=
    (Gs_mono K0 (by omega) (by omega : d-j-1 ≤ d)).trans hG
  have hkg : Kb K0 (d-j-1) ≤ Gm := (K_le_G (Kb K0 (d-j-1))).trans hg
  omega

/-- Additive source-cost bound for the existing logarithmic multiplier expression. -/
theorem mlE_cost_polynomial (K0 W Gm : Nat) (hK : 48 ≤ K0)
    (A : Nat → Nat → Nat) :
    ∀ (d L vL b : Nat) (σ : Nat → Nat),
      Kb K0 d ≤ Gm →
      Kb K0 d ^ 2 * L + 2*d*(Gm*Gm*(Gm*Gm)) ≤ W →
      vL < b → σ vL = L →
      cost σ A (mlE K0 d vL b) ≤
        d*(2000*(Gm+W+1)^6 + 7*W+82 +
          (W+1)*(4*Gm^4+6) + 4*d*Gm^4*(W+1))+1
  | 0, _, _, _, _, _, _, _, _ => by simp [mlE, cost]
  | d+1, L, vL, b, σ, hGm, hW, hb, hl => by
      let K := Kb K0 d
      let G := Gs K0 d
      obtain ⟨hKGm, hchild, hLW, hGGm, _⟩ :=
        weighted_chain_step K0 W Gm d L hK hGm hW
      let σ' := Function.update σ (b+1) (Lnext K G L)
      have ih := mlE_cost_polynomial K0 W Gm hK A d (Lnext K G L)
        (b+1) (b+2) σ' hKGm hchild (by omega) (Function.update_self _ _ _)
      have hLn := LnE_cost_polynomial (lpOf K0 d 0 vL) σ A (Gm+W)
        (by change K ≤ Gm+W; omega) (by change G ≤ Gm+W; omega)
        (by change σ vL ≤ Gm+W; omega)
      have hval := mlogN_le K0 W Gm hK d (Lnext K G L) hKGm hchild
      have heval : eval σ' A (mlE K0 d (b+1) (b+2)) = mlogN K0 d (Lnext K G L) :=
        eval_mlE K0 d (b+1) (b+2) _ σ' (by omega) (Function.update_self _ _ _)
      have ht : tB L ≤ W+1 := (tB_le L).trans (by omega)
      have hGpow : G^4 ≤ Gm^4 := Nat.pow_le_pow_left hGGm 4
      have hmul : tB L*(4*G^4+6) ≤ (W+1)*(4*Gm^4+6) :=
        Nat.mul_le_mul ht (by omega)
      have hleft : cost σ A (.mul (.lit (2*G^4)) (tBE vL)) ≤
          7*W+58+(W+1)*(4*Gm^4+6) := by
        simp only [cost, eval, tBE, hl]
        have he : (L+2)/3 = tB L := rfl
        rw [he]
        nlinarith only [hmul, hLW]
      have hformula : cost σ A (mlE K0 (d+1) vL b) =
          cost σ A (.mul (.lit (2*G^4)) (tBE vL)) +
          cost σ A (LevelEx.LnE (lpOf K0 d 0 vL)) +
          cost σ' A (mlE K0 d (b+1) (b+2)) +
          2*mlogN K0 d (Lnext K G L)+24 := by
        rw [mlE]
        have hnext := LevelEx.eval_LnE (P := lpOf K0 d 0 vL) (A := A) (lam := L) hl
        simp only [cost, eval_lett, hnext]
        change cost σ A (.mul (.lit (2*G^4)) (tBE vL)) +
          (cost σ A (LevelEx.LnE (lpOf K0 d 0 vL)) +
            cost σ' A (mlE K0 d (b+1) (b+2))+12) +
          2*eval σ' A (mlE K0 d (b+1) (b+2))+12 =
          cost σ A (.mul (.lit (2*G^4)) (tBE vL)) +
          cost σ A (LevelEx.LnE (lpOf K0 d 0 vL)) +
          cost σ' A (mlE K0 d (b+1) (b+2)) +
          2*mlogN K0 d (Lnext K G L)+24
        rw [heval]
        omega
      rw [hformula]
      have e4 : Gm*Gm*(Gm*Gm) = Gm^4 := by ring
      rw [e4] at hval
      let C := 2000*(Gm+W+1)^6+7*W+82+(W+1)*(4*Gm^4+6)
      have htotal : cost σ A (.mul (.lit (2*G^4)) (tBE vL)) +
          cost σ A (LevelEx.LnE (lpOf K0 d 0 vL)) +
          cost σ' A (mlE K0 d (b+1) (b+2)) +
          2*mlogN K0 d (Lnext K G L)+24 ≤
          (d+1)*(C+4*d*Gm^4*(W+1))+1 := by
        have algebra (q w x t : Nat) :
            (7*w+58+(w+1)*(4*x+6))+q+
              (t*(q+7*w+82+(w+1)*(4*x+6)+4*t*x*(w+1))+1)+
              2*(2*t*x*(w+1))+24 =
              (t+1)*(q+7*w+82+(w+1)*(4*x+6)+4*t*x*(w+1))+1 := by ring
        calc
          _ ≤ (7*W+58+(W+1)*(4*Gm^4+6))+
              2000*(Gm+W+1)^6+
              (d*(2000*(Gm+W+1)^6+7*W+82+
                (W+1)*(4*Gm^4+6)+4*d*Gm^4*(W+1))+1)+
              2*(2*d*Gm^4*(W+1))+24 :=
            Nat.add_le_add_right
              (Nat.add_le_add (Nat.add_le_add (Nat.add_le_add hleft hLn) ih)
                (Nat.mul_le_mul_left 2 hval)) 24
          _ = _ := algebra _ _ _ _
      exact htotal.trans (by
        change (d+1)*(C+4*d*Gm^4*(W+1))+1 ≤
          (d+1)*(C+4*(d+1)*Gm^4*(W+1))+1
        gcongr; omega)
end Factoring.Aux

namespace ECDLP.L60.NetFamily
open Factoring.Aux Ex

/-- Apply the existing family size contract to the actual multiplier expression;
no accepted-stage or DeepReq assumption is used. -/
theorem mlE_family_cost (F : NetFamily) (hS : F.Spec)
    (K0 ell n vL b : Nat) (hK : 48 ≤ K0)
    (σ : Nat → Nat) (A : Nat → Nat → Nat) (hb : vL < b)
    (hL : σ vL = F.Ltop (Kb K0 ell) (Gs K0 ell) n) :
    cost σ A (mlE K0 ell vL b) ≤
      ell*(2000*(Gs K0 ell+F.Wn K0 ell n+1)^6+
        7*F.Wn K0 ell n+82+(F.Wn K0 ell n+1)*(4*(Gs K0 ell)^4+6)+
        4*ell*(Gs K0 ell)^4*(F.Wn K0 ell n+1))+1 :=
  Factoring.Aux.mlE_cost_polynomial K0 (F.Wn K0 ell n) (Gs K0 ell) hK A
    ell _ vL b σ (K_le_G _) (chain_hyp1 hS hK ell n) hb hL
end ECDLP.L60.NetFamily


namespace TensorBoundaryBounds
open Factoring.Aux Ex ECDLP.L60 ECDLP.L65

/-- Shared size bounds for every candidate of the original bounded schedule search. -/
theorem edge_chain_uniform_parameters (n r L : Nat) (hr : r ≤ n) (hL : L ≤ 10*n) :
    let J := 3*(48+10*n)^8
    let W := 10000000*(n+1)*(40*n+4)*(1+J)+20*n*J^4
    ellOf L ≤ 10*n ∧ Gs K0u (ellOf L) ≤ J ∧
      (edgeFamily r).Wn K0u (ellOf L) L ≤ W ∧
      Kb K0u (ellOf L)^2*(edgeFamily r).Ltop (Kb K0u (ellOf L)) (Gs K0u (ellOf L)) L +
        2*(ellOf L)*(J*J*(J*J)) ≤ W := by
  let J := 3*(48+10*n)^8
  let C := 10000000*(n+1)
  let X := 40*n+4
  let W := C*X*(1+J)+20*n*J^4
  have hell : ellOf L ≤ 10*n := (ellOf_le L).trans hL
  have hK : Kb K0u (ellOf L) ≤ 48+10*n := by
    have h := Kb_ellStep_iter_le L L
    change Kb K0u (ellOf L) ≤ 48+L at h
    omega
  have hG : Gs K0u (ellOf L) ≤ J :=
    Nat.mul_le_mul_left 3 (Nat.pow_le_pow_left hK 8)
  have hX4 : Xs L^4 ≤ X := (Xs_X4_le L).trans (by dsimp [X]; omega)
  have hX3 : Xs L^3 ≤ X :=
    (Nat.pow_le_pow_right (Xs_pos L) (by decide : 3 ≤ 4)).trans hX4
  have hc : cE r ≤ C := Nat.mul_le_mul_left 10000000 (by omega)
  have hN : (edgeFamily r).Ntn K0u (ellOf L) L ≤ C*X*(1+J) := by
    calc
      _ ≤ C*X+C*(J*X) :=
        Nat.add_le_add (Nat.mul_le_mul hc hX4)
          (Nat.mul_le_mul hc (Nat.mul_le_mul hG hX3))
      _ = _ := by ring
  have hG4 : Gm4 K0u (ellOf L) ≤ J^4 := by
    have e : Gm4 K0u (ellOf L) = (Gs K0u (ellOf L))^4 := by unfold Gm4; ring
    rw [e]
    exact Nat.pow_le_pow_left hG 4
  have hW : (edgeFamily r).Wn K0u (ellOf L) L ≤ W := by
    calc
      _ ≤ C*X*(1+J)+2*(10*n)*J^4 :=
        Nat.add_le_add hN (Nat.mul_le_mul (Nat.mul_le_mul_left 2 hell) hG4)
      _ = W := by dsimp only [W]; ring
  have ht := (edgeFamily_spec r).total_le (Kb K0u (ellOf L)) (Gs K0u (ellOf L)) L
    (by have := Kb48_ge48 (ellOf L); omega)
  change Kb K0u (ellOf L)^2*(edgeFamily r).Ltop (Kb K0u (ellOf L)) (Gs K0u (ellOf L)) L ≤
    (edgeFamily r).Ntn K0u (ellOf L) L at ht
  have hi : Kb K0u (ellOf L)^2*(edgeFamily r).Ltop (Kb K0u (ellOf L)) (Gs K0u (ellOf L)) L +
      2*(ellOf L)*(J*J*(J*J)) ≤ W := calc
    _ ≤ C*X*(1+J)+2*(10*n)*(J*J*(J*J)) :=
      Nat.add_le_add (ht.trans hN) (Nat.mul_le_mul_right _ (Nat.mul_le_mul_left 2 hell))
    _ = W := by dsimp only [W]; ring
  exact ⟨hell, hG, hW, hi⟩

/-- Uniform arithmetic cost for all bounded-search candidates, including rejected
ones. Loading the family Ltop into the input store is separately priced. -/
theorem edge_mlE_cost_uniform (n r L vL b : Nat) (hr : r ≤ n) (hL : L ≤ 10*n)
    (σ : Nat → Nat) (A : Nat → Nat → Nat) (hb : vL < b)
    (hinput : σ vL = (edgeFamily r).Ltop (Kb K0u (ellOf L)) (Gs K0u (ellOf L)) L) :
    let J := 3*(48+10*n)^8
    let W := 10000000*(n+1)*(40*n+4)*(1+J)+20*n*J^4
    cost σ A (mlE K0u (ellOf L) vL b) ≤
      10*n*(2000*(J+W+1)^6+7*W+82+
        (W+1)*(4*J^4+6)+4*(10*n)*J^4*(W+1))+1 := by
  let J := 3*(48+10*n)^8
  let C := 10000000*(n+1)
  let X := 40*n+4
  let W := C*X*(1+J)+20*n*J^4
  change cost σ A (mlE K0u (ellOf L) vL b) ≤
    10*n*(2000*(J+W+1)^6+7*W+82+
      (W+1)*(4*J^4+6)+4*(10*n)*J^4*(W+1))+1
  obtain ⟨hell, hG, hW, _⟩ := edge_chain_uniform_parameters n r L hr hL
  have hcost := NetFamily.mlE_family_cost (edgeFamily r) (edgeFamily_spec r)
    K0u (ellOf L) L vL b (by decide) σ A hb hinput
  apply hcost.trans
  gcongr
end TensorBoundaryBounds

