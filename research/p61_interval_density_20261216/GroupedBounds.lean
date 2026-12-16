import P61Population

namespace IntervalDensity

variable {α : Type*} (s : Finset α) (m S R : α → ℕ) (t Q k : ℕ)
    (le : ∀ u ∈ s, t*m u ≤ Q*(k^2*S u+R u))

include le in
theorem allSum :
    t*(∑ u ∈ s, m u) ≤ Q*(k^2*(∑ u ∈ s, S u) + ∑ u ∈ s, R u) := by
  rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib, Finset.mul_sum]
  exact Finset.sum_le_sum le

include le in
/-- Bound the contribution of each scale meeting the threshold by its cap.
On the other scales the threshold bounds the target term. -/
theorem countSum (d ord cap : ℕ) (upper : ∀ u ∈ s, m u ≤ cap) :
    d * (t*(∑ u ∈ s, m u)) ≤ Q*(k^2*(s.card*ord) + d * ∑ u ∈ s, R u) +
      d*t*cap*(s.filter (fun u => ord ≤ d*S u)).card := by
  have point (u) (hu : u ∈ s) :
      d*(t*m u) ≤ Q*(k^2*ord + d*R u) + (if ord ≤ d*S u then d*t*cap else 0) := by
    split
    · rw [← mul_assoc]
      exact (Nat.mul_le_mul_left _ (upper u hu)).trans (Nat.le_add_left _ _)
    · next low =>
      rw [add_zero]
      refine (Nat.mul_le_mul_left d (le u hu)).trans ?_
      rw [mul_left_comm d Q, mul_add d, mul_left_comm d (k^2)]
      exact Nat.mul_le_mul_left _ (Nat.add_le_add_right
        (Nat.mul_le_mul_left _ (le_of_not_ge low)) _)
  have total := Finset.sum_le_sum point
  rw [Finset.sum_add_distrib, ← Finset.sum_filter, Finset.sum_const, smul_eq_mul,
    Nat.mul_comm _ (d*t*cap), ← Finset.mul_sum, ← Finset.mul_sum, ← Finset.mul_sum,
    Finset.sum_add_distrib, Finset.sum_const, smul_eq_mul, ← Finset.mul_sum,
    mul_left_comm s.card (k^2)] at total
  exact total

end IntervalDensity
#print axioms IntervalDensity.allSum
#print axioms IntervalDensity.countSum
