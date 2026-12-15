import H116FiberTrace

/-!
# H118 oriented signed holonomy

An anti-invariant binary observable reverses along the negation pair in an
odd-order scalar orbit.  Since scalar parity reverses on the same pair,
correctness for either member is equivalent to correctness for the other.
The concrete trace-fiber selector and finite-field character remain explicit
hypotheses of the experiment.
-/

namespace H118OrientedHolonomy

/-- If a binary observable complements under point negation, its correctness
as a scalar-parity bit is preserved across each odd-order negation pair. -/
theorem negAntiInvariant_binaryDecoder_pair_correct_iff
    {G : Type*} [AddCommGroup G]
    (P : G) (n k : ℕ) (bit : G → ℕ)
    (hn : n % 2 = 1) (hk : k ≤ n) (hnP : n • P = 0)
    (hbinary : ∀ Q, bit Q ≤ 1)
    (hanti : ∀ Q, bit (-Q) = 1 - bit Q) :
    bit (k • P) = k % 2 ↔
      bit ((n - k) • P) = (n - k) % 2 := by
  have horbit := H116FiberTrace.orbit_sub_eq_neg P n k hk hnP
  have hparity : (n - k) % 2 = 1 - k % 2 := by
    omega
  rw [horbit, hanti, hparity]
  have hbit := hbinary (k • P)
  omega

end H118OrientedHolonomy

#print axioms H118OrientedHolonomy.negAntiInvariant_binaryDecoder_pair_correct_iff
