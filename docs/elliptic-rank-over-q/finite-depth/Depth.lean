import Mathlib.Topology.Instances.Real.Lemmas
import Mathlib.Tactic.NormNum.IsSquare
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Data.Int.Interval
import Mathlib.Topology.Order.MonotoneConvergence

/-! Fixed-depth Selmer bounds in the full twist family of y² = x³ - x. -/
namespace EllipticRank.Depth

open Filter Topology
noncomputable section

/-- The split cubic and the three nonsquare tests from Smith II (3.1). -/
theorem base_checks :
    (∀ x : ℚ, x ^ 3 - x = x * (x - 1) * (x - (-1))) ∧
    ¬IsSquare (((-1 : ℚ) - 0) * (1 - 0)) ∧
    ¬IsSquare (((-1 : ℚ) - 1) * (0 - 1)) ∧
    ¬IsSquare (((0 : ℚ) - (-1)) * (1 - (-1))) := by
  refine ⟨fun x => by ring, ?_⟩
  norm_num

/-- PAlt(0 | 2m), with the empty product equal to one. -/
def dropMass (m : ℕ) : ℝ :=
  ∏ i ∈ Finset.range m, (1 - (1 / 4 : ℝ) ^ i / 2)

theorem drop_lower (m : ℕ) : (1 + 2 * (1 / 4 : ℝ) ^ m) / 3 ≤ dropMass m := by
  induction m with
  | zero => norm_num [dropMass]
  | succ m ih =>
    have h : (1 / 4 : ℝ) ^ m ≤ 1 :=
      pow_le_one₀ (by norm_num) (by norm_num)
    have hp : 0 ≤ (1 / 4 : ℝ) ^ m := by positivity
    have hw : 0 ≤ 1 - (1 / 4 : ℝ) ^ m / 2 := by linarith
    unfold dropMass at *
    rw [Finset.prod_range_succ, pow_succ]
    apply le_trans _ (mul_le_mul_of_nonneg_right ih hw)
    nlinarith [mul_nonneg hp (sub_nonneg.mpr h)]

def constant : ℝ := ⨅ m, dropMass m

theorem drop_limit : Tendsto dropMass atTop (𝓝 constant) := by
  have hn (m : ℕ) : 0 ≤ dropMass m :=
    le_trans (by positivity) (drop_lower m)
  apply tendsto_atTop_ciInf
  · apply antitone_nat_of_succ_le
    intro m
    have he : dropMass (m+1) = dropMass m * (1 - (1 / 4 : ℝ) ^ m / 2) := by
      simp only [dropMass, Finset.prod_range_succ]
    rw [he]
    exact mul_le_of_le_one_right (hn m) (sub_le_self _ (by positivity))
  · exact ⟨0, by rintro _ ⟨m, rfl⟩; exact hn m⟩

theorem limit_lower {c : ℝ} (hc : Tendsto dropMass atTop (𝓝 c)) :
    1 / 3 ≤ c := by
  apply ge_of_tendsto' hc
  intro m
  have hp : 0 ≤ (1 / 4 : ℝ) ^ m := by positivity
  linarith [drop_lower m]

/-- The reciprocal of the finite denominator in the initial mass. -/
def correction (r : ℕ) : ℝ :=
  ∏ i ∈ Finset.range r, (1 - (1 / 2 : ℝ) ^ (i+1))⁻¹

theorem correction_lower (r : ℕ) : 1 ≤ correction r := by
  induction r with
  | zero => simp [correction]
  | succ n ih =>
    unfold correction at *
    rw [Finset.prod_range_succ]
    have h : (1 / 2 : ℝ) ^ (n+1) < 1 :=
      pow_lt_one₀ (by norm_num) (by norm_num) (by omega)
    apply one_le_mul_of_one_le_of_one_le ih
    exact (one_le_inv₀ (by linarith)).mpr (sub_le_self _ (by positivity))

/-- Probability of the zero alternating matrix on r coordinates. -/
def stay (r : ℕ) : ℝ := (1 / 2 : ℝ) ^ (r * (r - 1) / 2)

/-- The first D+1 levels read 2m, followed by zeros at all later levels.
The level numbered 0 is 2-descent. -/
def profile (m D i : ℕ) := if i ≤ D then 2*m else 0

def mass (c : ℝ) (m D : ℕ) : ℝ :=
  (c / 2 * stay (2*m) * correction (2*m)) * stay (2*m) ^ D * dropMass m

theorem two_four_eight_mass (c : ℝ) : mass c 1 1 = c / 6 := by
  norm_num [mass, stay, correction, dropMass, Finset.prod_range_succ]
  ring

theorem mass_lower {c : ℝ} (hc : Tendsto dropMass atTop (𝓝 c)) (m D : ℕ) :
    stay (2*m) ^ (D+1) / 18 ≤ mass c m D := by
  have h1 := limit_lower hc
  have h2 := correction_lower (2*m)
  have hp : 0 ≤ (1 / 4 : ℝ) ^ m := by positivity
  have h3 : (1 : ℝ) / 3 ≤ dropMass m := by linarith [drop_lower m]
  have hs : 0 < stay (2*m) := by unfold stay; positivity
  have hc0 : 0 ≤ c := by linarith
  have hd : 0 ≤ dropMass m := by linarith
  have hk : 0 ≤ correction (2*m) := by linarith
  calc
    _ = (1 / 3 / 2 * stay (2*m) * 1) * stay (2*m) ^ D * (1 / 3) := by
      rw [pow_succ]
      ring
    _ ≤ _ := by
      unfold mass
      gcongr

/- Smith's parameter count uses all nonzero integers of absolute value < H. -/
open scoped Classical in
def samples (R : ℤ → ℕ → ℕ) (m D H : ℕ) : Finset ℤ :=
  (Finset.Ioo (-(H : ℤ)) (H : ℤ)).filter fun d => d ≠ 0 ∧ R d = profile m D

def frequency (R : ℤ → ℕ → ℕ) (m D H : ℕ) : ℝ :=
  ((samples R m D H).card : ℝ) / (2 * (H : ℝ))

/-- The specific specialization of Smith I, Theorem 1.5, used below. -/
def Distribution (R : ℤ → ℕ → ℕ) : Prop :=
  ∀ m D, Tendsto (frequency R m D) atTop (𝓝 (mass constant m D))

variable {R : ℤ → ℕ → ℕ} {rank : ℤ → ℕ}

theorem eventual_frequency (law : Distribution R) (m D : ℕ) :
    ∀ᶠ H in atTop, stay (2*m) ^ (D+1) / 36 < frequency R m D H := by
  have hp : 0 < stay (2*m) ^ (D+1) := by unfold stay; positivity
  apply (law m D).eventually
  exact lt_mem_nhds (by linarith [mass_lower drop_limit m D])

theorem plateau_exists (law : Distribution R) (m D : ℕ) :
    ∃ d, d ≠ 0 ∧ R d = profile m D := by
  classical
  obtain ⟨H, h⟩ := (eventual_frequency law m D).exists
  have hn : (samples R m D H).Nonempty := by
    by_contra he
    rw [frequency, Finset.not_nonempty_iff_eq_empty.mp he, Finset.card_empty,
      Nat.cast_zero, zero_div] at h
    exact (not_lt.mpr (by unfold stay; positivity)) h
  obtain ⟨d, hd⟩ := hn
  exact ⟨d, (Finset.mem_filter.mp hd).2⟩

/-- A single rank-zero twist defeats all the first D+1 upper bounds. -/
theorem simultaneous_failure (law : Distribution R)
    (kummer : ∀ d, d ≠ 0 → ∀ i, rank d ≤ R d i) (B D : ℕ) :
    ∃ d, d ≠ 0 ∧ rank d = 0 ∧ (∀ i ≤ D, B < R d i) ∧ R d (D+1) = 0 := by
  obtain ⟨d, hd, he⟩ := plateau_exists law (B/2+1) D
  have hz : R d (D+1) = 0 := by simp [he, profile]
  have hr := kummer d hd (D+1)
  refine ⟨d, hd, by omega, ?_, hz⟩
  intro i hi
  rw [he, profile, ite_eq_left hi]
  omega

theorem adaptive_depth_unbounded (law : Distribution R)
    (kummer : ∀ d, d ≠ 0 → ∀ i, rank d ≤ R d i)
    (B : ℕ) (choose : ℤ → ℕ)
    (certifies : ∀ d, d ≠ 0 → rank d = 0 → R d (choose d) ≤ B) (D : ℕ) :
    ∃ d, d ≠ 0 ∧ rank d = 0 ∧ D < choose d := by
  obtain ⟨d, hd, hr, hlevels, _⟩ := simultaneous_failure law kummer B D
  exact ⟨d, hd, hr, lt_of_not_ge fun h => (hlevels _ h).not_ge (certifies d hd hr)⟩

end
end EllipticRank.Depth
