import PrefixDriverCost

/-! Source-execution cost contracts. Input representation and scheduling premises remain explicit; adaptive input generation and complete bit execution are separate obligations. -/

namespace TensorBoundaryBounds
open ECDLP ECDLP.L61 ECDLP.L70 ECDLP.L77 ECDLP.L78 ECDLP.L92 ECDLP.L96
open Factoring.Aux Factoring.Aux.Ex Factoring.Aux.Copied Factoring.Aux.Copied.PLib
open scoped BigOperators
theorem prefix_canonical_batch_oracle :
    ∀ q, 1 ≤ q → ∃ threshold C, ∀ L N (xs : ℕ → Inst), threshold ≤ L →
      (∀ j < N, Nat.size (xs j).1 = L ∧ Gx (xs j) ∧ pre (xs j) = [] ∧
        (xs j).2.1 < (xs j).1 ∧ (xs j).2.2.1 < (xs j).1 ∧
        (xs j).2.2.2.1 < (xs j).1 ∧ (xs j).2.2.2.2.1 < (xs j).1) →
      let r := PrefixGrowingSchedule L
      let c := wrapCmd (lenCmd (r+1)) (oraC1 (r+1) 1400
        (ECDLP.L84.engCmd r (Ereal2 r) (gEreal2 r) (btReal2 r)))
      Keep c ∧ ∀ j < N,
        Orc c (startingMemory (encB (xs j))) (encB (xs j)).length
          (Zc (r+1) (xs j)) (okInst (r+1) (xs j)) (C*2^(L/q)) ∧
        (encB (xs j)).length ≤ 16*(L+1) := by
  classical
  intro q hq
  obtain ⟨threshold, C, hC⟩ := prefix_guarded_oracle_canonical q hq
  refine ⟨threshold, C, fun L N xs hn hx => ⟨prefix_guarded_oracle_keep L, ?_⟩⟩
  intro j hj
  obtain ⟨hsize, hG, hpre, ha, hb, hx, hy⟩ := hx j hj
  have ho : Orc (wrapCmd (lenCmd (PrefixGrowingSchedule (Nat.size (xs j).1)+1))
      (oraC1 (PrefixGrowingSchedule (Nat.size (xs j).1)+1) 1400
        (ECDLP.L84.engCmd (PrefixGrowingSchedule (Nat.size (xs j).1))
          (Ereal2 (PrefixGrowingSchedule (Nat.size (xs j).1)))
          (gEreal2 (PrefixGrowingSchedule (Nat.size (xs j).1)))
          (btReal2 (PrefixGrowingSchedule (Nat.size (xs j).1))))))
      (startingMemory (encB (xs j))) (encB (xs j)).length
      (Zc (PrefixGrowingSchedule (Nat.size (xs j).1)+1) (xs j))
      (okInst (PrefixGrowingSchedule (Nat.size (xs j).1)+1) (xs j))
      (C*2^(Nat.size (xs j).1/q)) := by
    refine ⟨fun st τ h0 hA h2 hbits _ => ?_⟩
    exact hC (xs j) (by omega) hG hpre ha hb hx hy τ st ⟨h0,hA,h2,hbits⟩
  have hlen : (encB (xs j)).length ≤ 16*(Nat.size (xs j).1+1) := by
    generalize he : xs j = x at *
    obtain ⟨p,a,b,xx,yy,π⟩ := x
    have hπ : π = [] := hpre
    subst π
    exact canonical_encB_length p a b xx yy ha.le hb.le hx.le hy.le
  exact ⟨by simpa only [hsize] using ho, by simpa only [hsize] using hlen⟩
end TensorBoundaryBounds
