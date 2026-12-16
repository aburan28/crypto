import RootIdentity

namespace SignedExtension
open InvariantForm IntervalTarget LiftMean WordEnergy.Family

variable {p h : ℕ} [Fact p.Prime] {A B : ZMod p} [(primary A B).IsElliptic]
    (c : Inputs h A B) (i : Labels (interval p h))

/-- Count distinct projected residual events for an ordered tuple of labels. -/
theorem projected : c.family.projected i ≤ 114688 :=
  FixedResultant.intervalBound c i (rootIdentity A B (SplitOrder.labelsAt i))

/-- Restoring the nonzero scale gives at most two occurrences per projection. -/
theorem occurrenceBound : c.family.occurrences i ≤ 229376 :=
  (c.family.two i).trans (Nat.mul_le_mul_left 2 (projected c i))

/-- Each event belongs to a unique ordered pair of seven-label words. -/
theorem residualTotal : c.family.counts.sum ≤ 229376 * h^14 := by
  have total : c.family.counts.sum ≤
      2 * ((Finset.univ : Finset (Labels (interval p h))).toList.map
        (fun _ => (114688 : ℕ))).sum :=
    WordEnergy.reindex (nz (ZMod p)) c.family.events (labelsOf (A := A) (B := B))
      (fun _ => 114688) (occurrenceBound c)
  rw [List.map_const', List.sum_replicate, WordEnergy.Family.size, intervalCard c.lo,
    smul_eq_mul, Nat.mul_comm (h^14), ← Nat.mul_assoc] at total
  exact total

/-- The mean bound over all nonzero scales, with the denominator cleared. -/
theorem residualMean : c.family.counts.sum ≤ 229376 * h^7 * (p-1) := by
  have bound := residualTotal c
  rw [show 14 = 7+7 from rfl, pow_add, ← Nat.mul_assoc] at bound
  exact bound.trans (Nat.mul_le_mul_left _ c.lo)

end SignedExtension
#print axioms SignedExtension.projected
#print axioms SignedExtension.occurrenceBound
#print axioms SignedExtension.residualTotal
#print axioms SignedExtension.residualMean
