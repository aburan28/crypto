import MachineHistoryProducerCost
import PrefixCanonicalBatchOracle
import PrefixCoverageCost

/-! Source-execution cost contracts. Input representation and scheduling premises remain explicit; adaptive input generation and complete bit execution are separate obligations. -/

namespace TensorBoundaryBounds
open ECDLP ECDLP.L61 ECDLP.L70 ECDLP.L77 ECDLP.L78 ECDLP.L92 ECDLP.L96
open Factoring.Aux Factoring.Aux.Ex Factoring.Aux.Copied Factoring.Aux.Copied.PLib
open scoped BigOperators
theorem prefix_produceHistory_cost (s : ℕ) :
    ∀ q, 1 ≤ q → ∃ threshold C, ∀ L p N (xs : ℕ → Inst), threshold ≤ L → p ≤ 2^L →
      (∀ j < N, Nat.size (xs j).1 = L ∧ Gx (xs j) ∧ pre (xs j) = [] ∧
        (xs j).2.1 < (xs j).1 ∧ (xs j).2.2.1 < (xs j).1 ∧
        (xs j).2.2.2.1 < (xs j).1 ∧ (xs j).2.2.2.2.1 < (xs j).1) →
      let r := PrefixGrowingSchedule L
      let c := wrapCmd (lenCmd (r+1)) (oraC1 (r+1) 1400
        (ECDLP.L84.engCmd r (Ereal2 r) (gEreal2 r) (btReal2 r)))
      N ≤ CanonicalDrawMultiplier r*(2*sInf {root : ℕ | p ≤ root^(r+1)}+s) →
      ∀ stream stage history k l h : ℕ,
      2 ≠ history → history ≠ 0 → stage ≠ 0 → stream ≠ stage → history ≠ stage →
      stream ≠ 0 → stream ≠ history →
      (drvZ (r+1) c).narrs ≤ history → (drvZ (r+1) c).narrs ≤ stream →
      (drvZ (r+1) c).nvars ≤ k+2 → 9 ≤ k+2 → k+7 ≤ l → l+9 < h →
      ∀ (st : St) (ino : ℕ → ℕ), st.ar stream 0 = N → ino 0 = 1 →
      (∀ b, st.ar 0 0 < b → st.ar 0 b = 0) →
      (∀ j < N, ino (j+1) = ino j+((encB (xs j)).length+1)) →
      (∀ j < N, st.ar stream (ino j) = (encB (xs j)).length) →
      (∀ j < N, ∀ b (hb : b < (encB (xs j)).length),
        decide (st.ar stream (ino j+(b+1)) ≠ 0) = (encB (xs j))[b]) →
      st.ar 0 0 ≤ 16*(L+1) →
      (Cmd.run (produceHistory (r+1) stream stage history k l h c) st).2 ≤ C*2^(L/q) := by
  intro q hq
  obtain ⟨threshold, Ce, hCe⟩ := prefix_canonical_batch_oracle (2*(2*q)) (by omega)
  obtain ⟨Db, hDb⟩ := driver_bound_rate_transfer 16 (2*q) (by omega)
  obtain ⟨Cp, hCp⟩ := ECDLP.L80.poly_subexp 1 (2*q) (by omega)
  obtain ⟨Cd, hCd⟩ := prefix_coverage_draws_subexponential s (2*q) (by omega)
  let K := 2*Db*(Ce+1)+(31*16+83)*Cp
  refine ⟨threshold, Cd*K+11, fun L p N xs hn hp hx hN stream stage history k l h
    hne hh0 hs0 hss hhs hstream0 hstreamh ha has hv hk hkl hlh st ino
    hcount hstart htail hin hlen hbits hinit => ?_⟩
  obtain ⟨hkeep, ho⟩ := hCe L N xs hn hx
  have hlength := fun j hj => (ho j hj).2
  have hD : ∀ j < N, drvBound (PrefixGrowingSchedule L+1) (encB (xs j)).length
      (Ce*2^(L/(2*(2*q)))) ≤ Db*(Ce+1)*2^(L/(2*q)) := by
    intro j hj
    exact hDb _ _ _ _ Ce (Nat.succ_le_succ (prefixGrowingSchedule_le L)) (hlength j hj) le_rfl
  have hc := produceHistory_uniform_cost (PrefixGrowingSchedule L) stream stage history k l h N _
    xs (fun _ => Ce*2^(L/(2*(2*q)))) hkeep (fun j hj => (ho j hj).1)
    hne hh0 hs0 hss hhs hstream0 hstreamh ha has hv hk hkl hlh st ino
    hcount hstart htail hin hlen hbits (16*(L+1)) (Db*(Ce+1)*2^(L/(2*q)))
    hinit hlength hD
  have hnBound : N ≤ Cd*2^(L/(2*q)) := hN.trans (hCd L p hp)
  have hpBound : L+1 ≤ Cp*2^(L/(2*q)) := by simpa only [pow_one] using hCp L
  have hper : 2*(Db*(Ce+1)*2^(L/(2*q)))+31*(16*(L+1))+83 ≤ K*2^(L/(2*q)) := by
    dsimp only [K]
    nlinarith
  have hexp : 2^(L/(2*q))*2^(L/(2*q)) ≤ 2^(L/q) := by
    rw [← pow_add]
    apply Nat.pow_le_pow_right (by omega)
    have hd := Factoring.Aux.mul_div_mul_le 2 q L
    omega
  calc
    _ ≤ N*(2*(Db*(Ce+1)*2^(L/(2*q)))+31*(16*(L+1))+83)+11 := hc
    _ ≤ (Cd*2^(L/(2*q)))*(K*2^(L/(2*q)))+11 :=
      Nat.add_le_add_right (Nat.mul_le_mul hnBound hper) 11
    _ = (Cd*K)*(2^(L/(2*q))*2^(L/(2*q)))+11 := by ring
    _ ≤ (Cd*K)*2^(L/q)+11 := Nat.add_le_add_right (Nat.mul_le_mul_left _ hexp) 11
    _ ≤ (Cd*K+11)*2^(L/q) := by nlinarith [Nat.one_le_two_pow (n := L/q)]
end TensorBoundaryBounds
