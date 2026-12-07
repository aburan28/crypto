import ScheduledCoverageCost
/-! One arity for every prefix-query length, with direct long-engine execution.
The outer search and command construction costs are not included in Cmd.run. -/

namespace TensorBoundaryBounds
open ECDLP ECDLP.L61 ECDLP.L65 ECDLP.L70 ECDLP.L92 ECDLP.L96
open Factoring.Aux Factoring.Aux.Copied Factoring.Aux.Copied.PLib

/-- Admit one stage over the whole length window; positive stages avoid lookup. -/
def PrefixStageAdmissible (s n : ℕ) : Prop :=
  (decide (s ≤ n ∧ (s = 0 ∨ T1 s ≤ n)) && (List.range (10 * n + 1)).all (fun L ↦
    decide (n ≤ L → ProductionStageAdmissible s L))) = true

instance prefixStageAdmissibleDecidable (s n : ℕ) :
    Decidable (PrefixStageAdmissible s n) := by
  unfold PrefixStageAdmissible
  infer_instance

/-- Choice-free bounded search for an arity shared by all prefix calls. -/
def PrefixGrowingSchedule (n : ℕ) : ℕ :=
  Nat.findGreatest (fun s ↦ PrefixStageAdmissible s n) n

theorem prefixGrowingSchedule_le (n : ℕ) : PrefixGrowingSchedule n ≤ n := by
  unfold PrefixGrowingSchedule
  exact Nat.findGreatest_le (P := fun s ↦ PrefixStageAdmissible s n) n

theorem prefixGrowingSchedule_admissible (n : ℕ) :
    PrefixStageAdmissible (PrefixGrowingSchedule n) n := by
  unfold PrefixGrowingSchedule
  apply Nat.findGreatest_spec (P := fun s ↦ PrefixStageAdmissible s n) (m := 0)
  · omega
  · simp [PrefixStageAdmissible, ProductionStageAdmissible]

theorem prefixGrowingSchedule_admissible_at (n L : ℕ)
    (hn : n ≤ L) (hL : L ≤ 10 * n) :
    ProductionStageAdmissible (PrefixGrowingSchedule n) L := by
  have h := prefixGrowingSchedule_admissible n
  simp only [PrefixStageAdmissible, Bool.and_eq_true,
    decide_eq_true_eq, List.all_eq_true] at h
  exact h.2 L (by simp; omega) hn

theorem prefixGrowingSchedule_long (n : ℕ) (hn : T1 0 ≤ n) :
    T1 (PrefixGrowingSchedule n) ≤ n := by
  have h := prefixGrowingSchedule_admissible n
  simp only [PrefixStageAdmissible, Bool.and_eq_true,
    decide_eq_true_eq, List.all_eq_true] at h
  rcases h.1.2 with hzero | hlong
  · simpa only [hzero] using hn
  · exact hlong

theorem prefixGrowingSchedule_eventually_unbounded :
    ScheduleEventuallyUnbounded PrefixGrowingSchedule := by
  intro m
  by_cases hm : m = 0
  · subst m
    exact ⟨0, fun _ _ ↦ Nat.zero_le _⟩
  obtain ⟨N, hN⟩ := productionExplicitExponent_eventually_unit
    m ((4808 + 1) * m) (by omega)
  refine ⟨max N (max m (T1 m)), fun n hn ↦ ?_⟩
  have hmN : m ≤ n := (le_max_left m (T1 m)).trans ((le_max_right _ _).trans hn)
  have htN : T1 m ≤ n := (le_max_right m (T1 m)).trans ((le_max_right _ _).trans hn)
  have hadm : PrefixStageAdmissible m n := by
    simp only [PrefixStageAdmissible, Bool.and_eq_true,
      decide_eq_true_eq, List.all_eq_true]
    refine ⟨⟨hmN, Or.inr htN⟩, fun L _hL hnL ↦ ?_⟩
    simp only [ProductionStageAdmissible, Bool.and_eq_true,
      decide_eq_true_eq, List.all_eq_true]
    refine ⟨hmN.trans hnL, fun j hj ↦ ?_⟩
    have hstrong := hN L (((le_max_left _ _).trans hn).trans hnL)
    have hjm : (4808 + 1) * (j + 1) ≤ (4808 + 1) * m :=
      Nat.mul_le_mul_left _ (by simpa using List.mem_range.mp hj)
    exact hstrong.trans (Nat.div_le_div_left hjm (by omega))
  unfold PrefixGrowingSchedule
  exact Nat.le_findGreatest (P := fun s ↦ PrefixStageAdmissible s n) hmN hadm

/-- One subexponential bound, measured in field bit length, across the window. -/
theorem prefix_engine_envelope_uniform :
    ∀ k, 1 ≤ k → ∃ C, ∀ n L, n ≤ L → L ≤ 10 * n →
      ConcreteExplicitEngineCost (PrefixGrowingSchedule n) L ≤ C * 2 ^ (n / k) := by
  intro k hk
  obtain ⟨N, hN⟩ := prefixGrowingSchedule_eventually_unbounded (10 * k)
  let baseC := ConcreteFullEngineCoefficient * 2 ^ 4808
  let C := baseC + ∑ n ∈ Finset.range N,
    ∑ L ∈ Finset.range (10 * n + 1),
      ConcreteExplicitEngineCost (PrefixGrowingSchedule n) L
  refine ⟨C, fun n L hn hL ↦ ?_⟩
  by_cases hlarge : N ≤ n
  · have hks := hN n hlarge
    have hadm := prefixGrowingSchedule_admissible_at n L hn hL
    simp only [ProductionStageAdmissible, Bool.and_eq_true,
      decide_eq_true_eq, List.all_eq_true] at hadm
    have hZ : ProductionExplicitExponent (PrefixGrowingSchedule n) L ≤
        L / ((4808 + 1) * (10 * k)) := by
      have h := hadm.2 (10 * k - 1) (by simp; omega)
      simpa [Nat.sub_add_cancel (show 1 ≤ 10 * k by omega)] using h
    have hdiv : L / (10 * k) ≤ n / k := by
      simpa only [Nat.mul_div_mul_left n k (by norm_num : 0 < 10)] using
        (Nat.div_le_div_right (c := 10 * k) hL)
    have hbase : baseC ≤ C := by dsimp [C]; omega
    calc
      ConcreteExplicitEngineCost (PrefixGrowingSchedule n) L ≤
          ConcreteFullEngineCoefficient *
            (2 ^ ProductionExplicitExponent (PrefixGrowingSchedule n) L + 1) ^ 4808 :=
        concrete_full_engine_envelope_polynomial _
      _ ≤ ConcreteFullEngineCoefficient *
          (2 ^ (4808 * (0 + 1)) * 2 ^ (L / (10 * k))) :=
        Nat.mul_le_mul_left _ (Factoring.Aux.pow_absorb 4808 (10 * k) 0 L
          (ProductionExplicitExponent (PrefixGrowingSchedule n) L)
          (by omega) (by simpa using hZ))
      _ = baseC * 2 ^ (L / (10 * k)) := by simp only [baseC, Nat.zero_add, Nat.mul_one, Nat.mul_assoc]
      _ ≤ C * 2 ^ (n / k) :=
        Nat.mul_le_mul hbase (Nat.pow_le_pow_right (by omega) hdiv)
  · have hm : n ∈ Finset.range N := by simp; omega
    have hLm : L ∈ Finset.range (10 * n + 1) := by simp; omega
    have hinner := Finset.single_le_sum
      (f := fun i ↦ ConcreteExplicitEngineCost (PrefixGrowingSchedule n) i)
      (fun _ _ ↦ Nat.zero_le _) hLm
    have houter := Finset.single_le_sum
      (f := fun i ↦ ∑ j ∈ Finset.range (10 * i + 1),
        ConcreteExplicitEngineCost (PrefixGrowingSchedule i) j)
      (fun _ _ ↦ Nat.zero_le _) hm
    have hcost : ConcreteExplicitEngineCost (PrefixGrowingSchedule n) L ≤ C := by
      dsimp [C]
      omega
    exact hcost.trans (by simpa using Nat.mul_le_mul_left C (Nat.one_le_two_pow (n := n / k)))

/-- Actual direct long-engine source cost at every valid prefix, with fixed arity. -/
theorem prefix_long_engine_runtime :
    ∀ k, 1 ≤ k → ∃ C, ∀ (x : Inst) (τ : List Bool),
      4 ≤ Nat.size x.1 → T1 0 ≤ Nat.size x.1 →
      Good (PrefixGrowingSchedule (Nat.size x.1) + 1) x τ →
      ∀ s : St, FrameIn' (PrefixGrowingSchedule (Nat.size x.1)) (redInp x τ) s →
        (Cmd.run (ECDLP.L84.engCmd (PrefixGrowingSchedule (Nat.size x.1))
          (Ereal2 (PrefixGrowingSchedule (Nat.size x.1)))
          (gEreal2 (PrefixGrowingSchedule (Nat.size x.1)))
          (btReal2 (PrefixGrowingSchedule (Nat.size x.1)))) s).2 ≤
          C * 2 ^ (Nat.size x.1 / k) := by
  intro k hk
  obtain ⟨C, hC⟩ := prefix_engine_envelope_uniform k hk
  refine ⟨C, fun x τ hsize hT0 hG s hF ↦ ?_⟩
  let n := Nat.size x.1
  let L := (redInp x τ).len
  let r := PrefixGrowingSchedule n
  have hr : r ≤ n := prefixGrowingSchedule_le n
  have hnL : n ≤ L := by
    dsimp [n, L, redInp, EdgeInp.len]
    omega
  have hLn : L ≤ 10 * n := by
    have hlen := ECDLP.L92.len_red_ub r x τ hG
    change 4 ≤ n at hsize
    change L ≤ 6 * n + 3 * (r + 1) + 1 at hlen
    omega
  have hT : T1 r ≤ L :=
    (prefixGrowingSchedule_long n hT0).trans hnL
  have hrun := concrete_long_engine_uniform_coefficient r
    (2 ^ ProductionExplicitExponent r L) x τ hG
    (productionExplicitExponent_req r L) hT s hF
  have henv : (Cmd.run (ECDLP.L84.engCmd r (Ereal2 r) (gEreal2 r) (btReal2 r)) s).2 ≤
      ConcreteExplicitEngineCost r L := by
    exact hrun.trans ((Nat.le_add_right _ 3).trans (long_branch_uniform_envelope le_rfl))
  exact henv.trans (hC n L hnL hLn)
end TensorBoundaryBounds
