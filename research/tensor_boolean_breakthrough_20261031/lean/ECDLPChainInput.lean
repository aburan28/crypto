import ECDLPChainArithmeticCost
namespace Factoring.Aux.Ex
/-- Actual modulus-bit arithmetic from loaded outer length and top width. -/
def mbnE (K0 d vN vL b : Nat) : Ex :=
  .add (.mul (.lit 2) (.add (.add (.var vN) (mlE K0 d vL b)) (.lit 4))) (.lit 1)
end Factoring.Aux.Ex
namespace Factoring.Aux
open Ex
/-- Component refinement to the original multiplier arithmetic. -/
theorem eval_mbnE (K0 d vN vL b : Nat) (σ : Nat → Nat)
    (A : Nat → Nat → Nat) (hL : vL < b) :
    eval σ A (mbnE K0 d vN vL b) = 2*(σ vN+mlogN K0 d (σ vL)+4)+1 := by
  have hm := eval_mlE (A := A) K0 d vL b (σ vL) σ hL rfl
  simp only [mbnE, Ex.eval, hm]
/-- All input arithmetic is charged, including the existing multiplier loop. -/
theorem mbnE_cost_exact (K0 d vN vL b : Nat) (σ : Nat → Nat)
    (A : Nat → Nat → Nat) (hL : vL < b) :
    cost σ A (mbnE K0 d vN vL b) = cost σ A (mlE K0 d vL b)+
      12*mlogN K0 d (σ vL)+10*σ vN+98 := by
  have hm := eval_mlE (A := A) K0 d vL b (σ vL) σ hL rfl
  simp only [mbnE, cost, Ex.eval, hm]
  ring
end Factoring.Aux
namespace ECDLP.L60.NetFamily
open Factoring.Aux Ex
/-- Instantiate the generic expression at the actual family top width. -/
theorem eval_mbnE_family (F : NetFamily) (K0 d n vN vL b : Nat)
    (σ : Nat → Nat) (A : Nat → Nat → Nat) (hb : vL < b)
    (hN : σ vN = n) (hL : σ vL = F.Ltop (Kb K0 d) (Gs K0 d) n) :
    eval σ A (mbnE K0 d vN vL b) = F.mbn K0 d n := by
  rw [eval_mbnE K0 d vN vL b σ A hb, hN, hL]
  rfl
end ECDLP.L60.NetFamily

namespace Factoring.Aux.Ex
/-- Compose the actual modulus-bit input with the existing bounded chain. -/
def zCE (K0 d vN vL b budget : Nat) : Ex :=
  .lett b (mbnE K0 d vN vL b)
    (chainMaxE K0 d vL b (b+1) (log2BudgetE budget))
end Factoring.Aux.Ex
namespace TensorBoundaryBounds
open Factoring.Aux Ex ECDLP.L60 ECDLP.L65
/-- The actual family exponent, without assuming mbn is preloaded. -/
theorem edge_zCE_eval (n r L vN vL b : Nat) (hr : r ≤ n) (hL : L ≤ 10*n)
    (σ : Nat → Nat) (A : Nat → Nat → Nat) (hb : vL < b)
    (hN : σ vN = L)
    (hi : σ vL = (edgeFamily r).Ltop (Kb K0u (ellOf L)) (Gs K0u (ellOf L)) L) :
    eval σ A (zCE K0u (ellOf L) vN vL b (380+66*(n+1))) =
      (edgeFamily r).zC (ellOf L) L := by
  have hm := NetFamily.eval_mbnE_family (edgeFamily r) K0u (ellOf L) L vN vL b σ A hb hN hi
  rw [zCE, eval_lett, hm]
  apply edge_chainMaxE_budget_eval n r L vL b (b+1) hr hL (by omega) (by omega)
  · rw [Function.update_of_ne (by omega : vL ≠ b)]
    exact hi
  · exact Function.update_self _ _ _
end TensorBoundaryBounds

namespace TensorBoundaryBounds
open Factoring.Aux Ex ECDLP.L60 ECDLP.L65
/-- Uniform cost of computing the modulus-bit input from n and Ltop. -/
theorem edge_mbnE_cost_uniform (n r L vN vL b : Nat) (hr : r ≤ n) (hL : L ≤ 10*n)
    (σ : Nat → Nat) (A : Nat → Nat → Nat) (hb : vL < b)
    (hN : σ vN = L)
    (hi : σ vL = (edgeFamily r).Ltop (Kb K0u (ellOf L)) (Gs K0u (ellOf L)) L) :
    let J := 3*(48+10*n)^8
    let W := 10000000*(n+1)*(40*n+4)*(1+J)+20*n*J^4
    let B := 20*n+40*n*J^4*(W+1)+9
    let U := 10*n*(2000*(J+W+1)^6+7*W+82+(W+1)*(4*J^4+6)+4*(10*n)*J^4*(W+1))+1
    cost σ A (mbnE K0u (ellOf L) vN vL b) ≤ U+12*B+100*n+98 := by
  let J := 3*(48+10*n)^8
  let W := 10000000*(n+1)*(40*n+4)*(1+J)+20*n*J^4
  let B := 20*n+40*n*J^4*(W+1)+9
  let U := 10*n*(2000*(J+W+1)^6+7*W+82+(W+1)*(4*J^4+6)+4*(10*n)*J^4*(W+1))+1
  have hc : cost σ A (mlE K0u (ellOf L) vL b) ≤ U :=
    edge_mlE_cost_uniform n r L vL b hr hL σ A hb hi
  have hm : (edgeFamily r).mbn K0u (ellOf L) L ≤ B := edge_chain_mbn_uniform n r L hr hL
  have hv : mlogN K0u (ellOf L) (σ vL) ≤ B := by
    rw [hi]
    dsimp only [NetFamily.mbn, NetFamily.Mof] at hm
    omega
  change cost σ A (mbnE K0u (ellOf L) vN vL b) ≤ U+12*B+100*n+98
  rw [mbnE_cost_exact K0u (ellOf L) vN vL b σ A hb, hN]
  omega

/-- Price the computed input, its binding, and the bounded chain together. -/
theorem edge_zCE_cost_uniform (n r L vN vL b : Nat) (hr : r ≤ n) (hL : L ≤ 10*n)
    (σ : Nat → Nat) (A : Nat → Nat → Nat) (hb : vL < b)
    (hN : σ vN = L)
    (hi : σ vL = (edgeFamily r).Ltop (Kb K0u (ellOf L)) (Gs K0u (ellOf L)) L) :
    let J := 3*(48+10*n)^8
    let W := 10000000*(n+1)*(40*n+4)*(1+J)+20*n*J^4
    let B := 20*n+40*n*J^4*(W+1)+9
    let R := J+W+B
    let U := 10*n*(2000*(J+W+1)^6+7*W+82+(W+1)*(4*J^4+6)+4*(10*n)*J^4*(W+1))+1
    cost σ A (zCE K0u (ellOf L) vN vL b (380+66*(n+1))) ≤
      U+12*B+100*n+110+(10*n+1)*((64*(8*R+131)^3)^dp log2E+8000*(R+1)^6+53) := by
  let τ := Function.update σ b ((edgeFamily r).mbn K0u (ellOf L) L)
  have ht : τ vL = (edgeFamily r).Ltop (Kb K0u (ellOf L)) (Gs K0u (ellOf L)) L := by
    dsimp only [τ]
    rw [Function.update_of_ne (by omega : vL ≠ b)]
    exact hi
  have hm := NetFamily.eval_mbnE_family (edgeFamily r) K0u (ellOf L) L vN vL b σ A hb hN hi
  have hc := edge_chainMaxE_cost_uniform n r L vL b (b+1) hr hL (by omega) (by omega) τ A ht
    (Function.update_self _ _ _)
  have hbnd := edge_mbnE_cost_uniform n r L vN vL b hr hL σ A hb hN hi
  rw [zCE, cost, hm]
  dsimp only at hc hbnd ⊢
  change cost σ A (mbnE K0u (ellOf L) vN vL b)+
    cost τ A (chainMaxE K0u (ellOf L) vL b (b+1) (log2BudgetE (380+66*(n+1))))+12 ≤ _
  omega
end TensorBoundaryBounds
