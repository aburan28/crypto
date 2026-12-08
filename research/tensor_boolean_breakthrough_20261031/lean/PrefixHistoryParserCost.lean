import MachineHistoryParserBudget
import MachineHistoryPreparedCost
import PrefixCoverageCost
import ECDLPScheduledArithmeticClosure

/-! Source-execution cost contracts. Input representation and scheduling premises remain explicit; adaptive input generation and complete bit execution are separate obligations. -/

namespace TensorBoundaryBounds
open ECDLP ECDLP.L61 ECDLP.L70 ECDLP.L77 ECDLP.L78 ECDLP.L92 ECDLP.L96
open Factoring.Aux Factoring.Aux.Ex Factoring.Aux.Copied Factoring.Aux.Copied.PLib
open scoped BigOperators
open PrimeHowellBitCost
theorem prefix_parser_budget_along_schedule :
    AlongScheduleSubexponential (fun r L =>
      let B := 2^(L/(r+1)+1)
      let E := (r+1)*(16*(L+1)+1)+1
      (r+1)*(105+(Nat.size B+1)*(40*(B+1)+2*(Nat.size B+1)+59+4*(r+1))+1)+
        98+31*(r+1)+2*(Nat.size B+1)*(2*(r+1)+6)+18*E+45)
      PrefixGrowingSchedule := by
  have hi := alongScheduleSubexponential_input PrefixGrowingSchedule
  have hr : AlongScheduleSubexponential (fun r _ => r) PrefixGrowingSchedule := by
    intro k hk
    obtain ⟨C, hC⟩ := hi k hk
    exact ⟨C, fun L => (prefixGrowingSchedule_le L).trans (hC L)⟩
  have hb := covering_root_envelope_along_unbounded_schedule
    PrefixGrowingSchedule prefixGrowingSchedule_eventually_unbounded
  have hs : AlongScheduleSubexponential
      (fun r L => Nat.size (2^(L/(r+1)+1))) PrefixGrowingSchedule := by
    apply alongScheduleSubexponential_of_le _ hb
    intro r L
    exact Nat.size_le.mpr (Nat.lt_two_pow_self)
  have hc := fun c => alongScheduleSubexponential_const c PrefixGrowingSchedule
  have hr1 := alongScheduleSubexponential_add hr (hc 1)
  have hb1 := alongScheduleSubexponential_add hb (hc 1)
  have hs1 := alongScheduleSubexponential_add hs (hc 1)
  have hi1 := alongScheduleSubexponential_add hi (hc 1)
  have hE := alongScheduleSubexponential_add
    (alongScheduleSubexponential_mul hr1
      (alongScheduleSubexponential_add (alongScheduleSubexponential_mul (hc 16) hi1) (hc 1))) (hc 1)
  have hinner := alongScheduleSubexponential_add
    (alongScheduleSubexponential_add
      (alongScheduleSubexponential_add (alongScheduleSubexponential_mul (hc 40) hb1)
        (alongScheduleSubexponential_mul (hc 2) hs1)) (hc 59))
    (alongScheduleSubexponential_mul (hc 4) hr1)
  have hhead := alongScheduleSubexponential_mul hr1
    (alongScheduleSubexponential_add
      (alongScheduleSubexponential_add (hc 105) (alongScheduleSubexponential_mul hs1 hinner)) (hc 1))
  exact alongScheduleSubexponential_add
    (alongScheduleSubexponential_add
      (alongScheduleSubexponential_add
        (alongScheduleSubexponential_add
          (alongScheduleSubexponential_add hhead (hc 98))
          (alongScheduleSubexponential_mul (hc 31) hr1))
        (alongScheduleSubexponential_mul (alongScheduleSubexponential_mul (hc 2) hs1)
          (alongScheduleSubexponential_add (alongScheduleSubexponential_mul (hc 2) hr1) (hc 6))))
      (alongScheduleSubexponential_mul (hc 18) hE)) (hc 45)

theorem prefix_parser_batch_budget_along_schedule (s : ℕ) :
    AlongScheduleSubexponential (fun r L =>
      let B := 2^(L/(r+1)+1)
      let E := (r+1)*(16*(L+1)+1)+1
      CanonicalDrawBudgetEnvelope s r L * ((r+1)*(105+(Nat.size B+1)*(40*(B+1)+2*(Nat.size B+1)+59+4*(r+1))+1)+
        98+31*(r+1)+2*(Nat.size B+1)*(2*(r+1)+6)+18*E+45)+
        11*CanonicalDrawBudgetEnvelope s r L+25) PrefixGrowingSchedule := by
  have hd := prefix_draw_budget_envelope_along_schedule s
  exact alongScheduleSubexponential_add
    (alongScheduleSubexponential_add
      (alongScheduleSubexponential_mul hd prefix_parser_budget_along_schedule)
      (alongScheduleSubexponential_mul (alongScheduleSubexponential_const 11 _) hd))
    (alongScheduleSubexponential_const 25 _)

theorem prefix_actual_parser_batch_budget (s : ℕ) :
    ∀ k, 1 ≤ k → ∃ C, ∀ L p N : ℕ, p ≤ 2^L →
      let r := PrefixGrowingSchedule L
      let B := sInf {root : ℕ | p ≤ root^(r+1)}
      let E := (r+1)*(16*(L+1)+1)+1
      N ≤ CanonicalDrawMultiplier r*(2*B+s) →
      N*((r+1)*(105+(Nat.size B+1)*(40*(B+1)+2*(Nat.size B+1)+59+4*(r+1))+1)+
        98+31*(r+1)+2*(Nat.size B+1)*(2*(r+1)+6)+18*E+45)+11*N+25 ≤ C*2^(L/k) := by
  intro k hk
  obtain ⟨C, hC⟩ := prefix_parser_batch_budget_along_schedule s k hk
  refine ⟨C, fun L p N hp hN => ?_⟩
  have hb := minimal_covering_root_binary_bound p (PrefixGrowingSchedule L) L hp
  have hs := Nat.size_le_size hb
  have hd : N ≤ CanonicalDrawBudgetEnvelope s (PrefixGrowingSchedule L) L :=
    hN.trans (Nat.mul_le_mul_left _ (Nat.add_le_add_right (Nat.mul_le_mul_left 2 hb) s))
  apply le_trans ?_ (hC L)
  dsimp only
  gcongr

theorem prefix_prepared_historyPositions_cost (s : ℕ) :
    ∀ q, 1 ≤ q → ∃ C, ∀ L p N source input payload output flags positions k : ℕ,
    p ≤ 2^L →
    source ≠ input → source ≠ payload → source ≠ output → source ≠ flags →
    input ≠ payload → payload ≠ output →
    4 ≤ k → (taggedLabelArray input payload output).nvars ≤ k →
    ∀ (st : St) (offset len : ℕ → ℕ),
    st.ar source 0 = N → offset 0 = 1 →
    (∀ j < N, offset (j+1) = offset j + (len j+1)) →
    (∀ j < N, st.ar source (offset j) = len j) →
    let r := PrefixGrowingSchedule L
    let B := sInf {root : ℕ | p ≤ root^(r+1)}
    (∀ j < N, len j ≤ (r+1)*(16*(L+1)+1)+1) →
    N ≤ CanonicalDrawMultiplier r*(2*B+s) →
    (Cmd.run (.seq (prepareHistoryParser (Nat.size B+1) (2*B) (r+1))
      (historyPositions source input payload output flags positions k)) st).2 ≤ C*2^(L/q) := by
  intro q hq
  obtain ⟨C, hC⟩ := prefix_actual_parser_batch_budget s q hq
  refine ⟨C, fun L p N source input payload output flags positions k hp hsi hsp hso hsf hip hpo hk hv
    st offset len hcount hstart hoff hlen hE hN => ?_⟩
  have hc := prepared_historyPositions_cost
    (sInf {root : ℕ | p ≤ root^(PrefixGrowingSchedule L+1)}) (PrefixGrowingSchedule L)
    source input payload output flags positions k N hsi hsp hso hsf hip hpo hk hv
    st offset len hcount hstart hoff hlen
  have hu := parser_uniform_sum_budget
    (sInf {root : ℕ | p ≤ root^(PrefixGrowingSchedule L+1)}) (PrefixGrowingSchedule L) N
    ((PrefixGrowingSchedule L+1)*(16*(L+1)+1)+1) len hE
  exact hc.trans (hu.trans (hC L p N hp hN))
end TensorBoundaryBounds
