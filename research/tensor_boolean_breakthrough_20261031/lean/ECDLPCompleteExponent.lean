import ECDLPEPolySetupCost
import ECDLPZPSetupCost

namespace TensorBoundaryBounds
open Factoring.Aux Ex ECDLP.L60 ECDLP.L65 ECDLP.L72

def edgeExponentBodyE (r d n : Nat) : Ex :=
  .add (.mul (.lit 16)
    (.add (.add (.add (edgeEFamFromWidth r) (edgeEPolyFromSetupE r))
      (chainMaxE K0u d 12 13 14 (log2BudgetE (380+66*(n+1)))))
      (edgeZPFromSetupE r))) (.lit 127)

theorem eval_edgeExponentBodyE (n r L : Nat) (hr : r ≤ n) (hL : L ≤ 10*n)
    (σ : Nat → Nat) (A : Nat → Nat → Nat)
    (h0 : σ 0 = L) (h5 : σ 5 = Kb K0u (ellOf L))
    (h6 : σ 6 = Gs K0u (ellOf L)) (h11 : σ 11 = sOf L)
    (h307 : σ 307 = ellOf L)
    (h12 : σ 12 = (edgeFamily r).Ltop (Kb K0u (ellOf L)) (Gs K0u (ellOf L)) L)
    (h13 : σ 13 = (edgeFamily r).mbn K0u (ellOf L) L) :
    eval σ A (edgeExponentBodyE r (ellOf L) n) = ProductionExplicitExponent r L := by
  have hf := eval_edgeEFamFromWidth r (Kb K0u (ellOf L)) (Gs K0u (ellOf L)) L σ A h5 h6 h11 h12
  have hp := eval_edgeEPolyFromSetupE r L (Kb K0u (ellOf L)) (Gs K0u (ellOf L))
    ((edgeFamily r).mbn K0u (ellOf L) L) σ A h0 h5 h6 h11 h13
  have hc := edge_chainMaxE_budget_eval n r L 12 13 14 hr hL (by decide) (by decide) σ A h12 h13
  have hz := eval_edgeZPFromSetupE r (ellOf L) L σ A h0 h5 h6 h11 h307 h13
  change 16 * (((eval σ A (edgeEFamFromWidth r) + eval σ A (edgeEPolyFromSetupE r)) +
    eval σ A (chainMaxE K0u (ellOf L) 12 13 14 (log2BudgetE (380+66*(n+1))))) +
    eval σ A (edgeZPFromSetupE r)) + 127 = _
  rw [hf, hp, hc, hz]
  rfl

def edgeExponentSharedE (r d n : Nat) : Ex :=
  .lett 13 (mbnE K0u d 0 12 13) (edgeExponentBodyE r d n)

theorem eval_edgeExponentSharedE (n r L : Nat) (hr : r ≤ n) (hL : L ≤ 10*n)
    (σ : Nat → Nat) (A : Nat → Nat → Nat)
    (h0 : σ 0 = L) (h5 : σ 5 = Kb K0u (ellOf L))
    (h6 : σ 6 = Gs K0u (ellOf L)) (h11 : σ 11 = sOf L)
    (h307 : σ 307 = ellOf L)
    (h12 : σ 12 = (edgeFamily r).Ltop (Kb K0u (ellOf L)) (Gs K0u (ellOf L)) L) :
    eval σ A (edgeExponentSharedE r (ellOf L) n) = ProductionExplicitExponent r L := by
  have hm := NetFamily.eval_mbnE_family (edgeFamily r) K0u (ellOf L) L 0 12 13 σ A
    (by decide) h0 h12
  rw [edgeExponentSharedE, eval_lett, hm]
  apply eval_edgeExponentBodyE n r L hr hL
  · simpa using h0
  · simpa using h5
  · simpa using h6
  · simpa using h11
  · simpa using h307
  · simpa using h12
  · exact Function.update_self _ _ _

theorem edgeExponentBodyE_cost (r d n : Nat) (σ : Nat → Nat) (A : Nat → Nat → Nat) :
    let f := edgeEFamFromWidth r
    let p := edgeEPolyFromSetupE r
    let c := chainMaxE K0u d 12 13 14 (log2BudgetE (380+66*(n+1)))
    let z := edgeZPFromSetupE r
    cost σ A (edgeExponentBodyE r d n) =
      cost σ A f + cost σ A p + cost σ A c + cost σ A z +
      2*eval σ A p + 2*eval σ A c + 2*eval σ A z +
      38*(eval σ A f + eval σ A p + eval σ A c + eval σ A z) + 312 := by
  dsimp only
  conv_lhs => unfold edgeExponentBodyE; rw [cost, cost, cost, cost, cost]
  simp only [cost, eval]
  ring
end TensorBoundaryBounds
