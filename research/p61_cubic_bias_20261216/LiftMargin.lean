import CubicEstimate
import P61Bound

noncomputable section
namespace CubicBias
open LiftMean Polynomial

variable {p : ℕ} [Fact p.Prime]

/-- Both cubics used in the lift count have leading coefficient one, even
when a lower coefficient vanishes. -/
theorem traceBound (A B : ZMod p) (n : ℕ) (hn : n < 3) (a b : ℤ)
    (bound : ∀ f : (ZMod p)[X], f.natDegree = 3 →
      a * (|∑ x, quadraticChar (ZMod p) (f.eval x)| + 1) ≤ b) :
    a * (|trace (fun x => x^3 + A*x^n + B)| + 1) ≤ b := by
  let f := X^3 + C A * X^n + C B
  have low : (C A * X^n).natDegree < (X^3 : (ZMod p)[X]).natDegree := by
    refine lt_of_le_of_lt natDegree_mul_le ?_
    rw [natDegree_C, zero_add, natDegree_X_pow, natDegree_X_pow]
    exact hn
  have deg : f.natDegree = 3 := by
    unfold f
    rw [natDegree_add_eq_left_of_natDegree_lt, natDegree_add_eq_left_of_natDegree_lt low,
      natDegree_X_pow]
    rw [natDegree_C, natDegree_add_eq_left_of_natDegree_lt low, natDegree_X_pow]
    decide
  simpa [trace, f] using bound f deg

/-- Combining the two character sum bounds costs at most one part in 120
of the nonzero scales for each nonzero label. -/
theorem labelLower (odd : ringChar (ZMod p) ≠ 2) (A B t : ZMod p) (hB : B ≠ 0)
    (ht : t ≠ 0) (hp : 32^7 ≤ p) :
    119 * ((nz (ZMod p)).card : ℤ) ≤ 120 * ∑ u ∈ nz (ZMod p), lifts A B t u := by
  have bound (f) (deg) := bias f deg hp
  have h : 240 * (|trace (cubic A B)| + 1) ≤ (p : ℤ) - 1 := by
    simpa only [trace, cubic, pow_one] using traceBound A B 1 (by decide) _ _ bound
  have k : 240 * (|trace (dual A B)| + 1) ≤ (p : ℤ) - 1 :=
    traceBound A (B^2) 2 (by decide) _ _ bound
  have card : ((nz (ZMod p)).card : ℤ) = (p : ℤ) - 1 := by
    unfold nz
    rw [Finset.card_erase_of_mem (Finset.mem_univ _), Finset.card_univ,
      Nat.cast_sub (Fintype.card_pos : 1 ≤ Fintype.card (ZMod p)), Nat.cast_one, ZMod.card]
  have hpos := le_abs_self (trace (cubic A B))
  have kpos := le_abs_self (trace (dual A B))
  have kneg := neg_le_abs (trace (dual A B))
  rw [labelSum odd A B t hB ht, card]
  rcases quadraticChar_dichotomy ht with e|e <;> rw [e] <;>
    rcases quadraticChar_dichotomy hB with b|b <;> rw [b] <;> omega

theorem total (odd : ringChar (ZMod p) ≠ 2) (A B : ZMod p) (hB : B ≠ 0)
    (s : Finset (ZMod p)) (hnz : ∀ t ∈ s, t ≠ 0) (hp : 32^7 ≤ p) :
    119 * (s.card : ℤ) * (nz (ZMod p)).card ≤
      120 * ∑ u ∈ nz (ZMod p), volume A B s u := by
  have bound := Finset.sum_le_sum (s := s) fun t ht =>
    labelLower odd A B t hB (hnz t ht) hp
  rw [Finset.sum_const, nsmul_eq_mul] at bound
  unfold volume
  rw [Finset.sum_comm, Finset.mul_sum, mul_comm 119, mul_assoc]
  exact bound

variable {β : Type*} [DecidableEq β] {A B : ZMod p} {s : Finset (ZMod p)} {z : ℚ}
    (d : WordEnergy.Family A B s z β)

/-- Apply the lift sum directly to the family, keeping repeated models. -/
theorem mean :
    119 * (s.card : ℚ) * d.es.length ≤ 120 * (d.es.map IntervalEnergy.Model.f).sum := by
  have hp := d.large
  rw [ZMod.card] at hp
  have bound := total d.odd A B d.nzB s d.labels (by exact_mod_cast hp)
  have rat : 119 * (s.card : ℚ) * (nz (ZMod p)).card ≤
      120 * ∑ u ∈ nz (ZMod p), (volume A B s u : ℚ) := by
    exact_mod_cast bound
  simp only [WordEnergy.Family.es, List.length_map, Finset.length_toList, List.map_map,
    Finset.sum_map_toList]
  rw [Finset.sum_congr (s₁ := nz (ZMod p)) (s₂ := nz (ZMod p)) rfl
    (show ∀ u ∈ nz (ZMod p), (IntervalEnergy.Model.f ∘ d.model) u =
      (volume A B s u : ℚ) from fun u _ => d.aligned u)]
  exact rat

theorem mass : (d.es.length : ℚ) * IntervalClip.W s.card z ≤
    12 * (d.es.map IntervalEnergy.Model.w).sum :=
  FirstMoment.acceptance _ d.wide d.zero.1 (FirstMoment.weightFloor d.wide d.zero.1 d.zero.2).1.le
    d.fit (mean d)

end CubicBias

#print axioms CubicBias.traceBound
#print axioms CubicBias.labelLower
#print axioms CubicBias.total
#print axioms CubicBias.mean
#print axioms CubicBias.mass
