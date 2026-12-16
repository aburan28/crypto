import TargetDensity

namespace IntervalDensity.P61
open SignedExtension.P61 LiftMean

/-- Keep the finite linear arithmetic separate from the curve definitions. -/
private theorem checkMean (m s r : ℕ)
    (lower : 896734465867500565461408000 * (420^7 * (2305843009213693951-1)) ≤
      420000000 * m)
    (upper : r ≤ 229376 * 420^14)
    (bound : (2*252665-5040) * m ≤ 420^7 * (252665^2 * s + r)) :
    8450262998127 * (2305843009213693951-1) ≤ s := by
  norm_num at *
  omega

private theorem checkDensity (s n : ℕ)
    (lower : 8450262998127 * (2305843009213693951-1) ≤ s)
    (ord : n ≤ 2305843009213693951 + 12148001992) :
    (2305843009213693951-1) * n ≤ 272873 * s := by
  norm_num at *
  omega

private theorem checkFreq (m n r g : ℕ)
    (lower : 896734465867500565461408000 * (420^7 * (2305843009213693951-1)) ≤
      420000000 * m)
    (ord : n ≤ 2305843009213693951 + 12148001992)
    (upper : r ≤ 229376 * 420^14)
    (bound : 800000 * ((2*430000-5040) * m) ≤
      420^7 * (430000^2 * ((2305843009213693951-1) * n) + 800000 * r) +
      800000 * (2*430000-5040) * (value 420 shifts + 420 * slope 420 shifts) * (420^7 * g)) :
    2305843009213693951-1 ≤ 20 * g := by
  rw [show value 420 shifts + 420*slope 420 shifts = 17245716118785504000 by decide] at bound
  norm_num at *
  omega

private theorem rescale (n f : ℕ) (s : 1000000 * (420*n) ≤ 1000000 * f + 5*n) :
    420000000 * (420*n) ≤ 420000000 * f + 5*(420*n) := by omega

private theorem lowerBound {α : Type*} (s : Finset α) (f : α → ℕ) (n : ℕ)
    (size : s.card = n)
    (low : 1000000 * (420*n) ≤ 1000000 * (∑ u ∈ s, f u) + 5*n) :
    896734465867500565461408000 * (420^7 * n) ≤
      420000000 * ∑ u ∈ s, mass 420 420 (f u) := by
  subst n
  have b := massFloor s f 420 420 5 420000000 (rescale _ _ low)
  rw [show 420000000*value 420 shifts - 5*420*slope 420 shifts =
      896734465867500565461408000 by decide] at b
  exact b

/-- Resolve the finite field instance before fixing the numerical prime. -/
private theorem modelLower {q : ℕ} [Fact q.Prime] [NeZero q] (a b : ZMod q)
    (low : 1000000 * (420 * (q-1)) ≤
       1000000 * (∑ u ∈ nz (ZMod q), letters 420 a b u) + 5*(q-1)) :
    896734465867500565461408000 * (420^7 * (q-1)) ≤ 420000000 * budget 420 420 a b :=
  lowerBound (nz (ZMod q)) (letters 420 a b) (q-1) (scaleSize q) low

theorem populationBudget :
    896734465867500565461408000 * (420^7 * (p-1)) ≤ 420000000 * budget 420 420 A B :=
  modelLower A B sharp

/-- A lower bound on the mean number of distinct positive affine targets.
Use the unrounded total residual bound from the explicit instance. -/
theorem mean :
    8450262998127 * (p-1) ≤ IntervalDensity.total 420 A B :=
  checkMean _ _ _ populationBudget totalBound
    (aggregate inputs 420 (by decide) (by decide) 252665 (by decide))

theorem density :
    (p-1) * Nat.card (primary A B).Point ≤ 272873 * IntervalDensity.total 420 A B :=
  checkDensity _ _ mean orderP61

/-- At least five percent of scales have support at least one part in
800,000 of the full group. No weighting or subsequent rates enter. -/
theorem frequency : p-1 ≤ 20 * (many 420 A B 800000).card :=
  checkFreq _ _ _ _ populationBudget orderP61 totalBound
    (threshold inputs 420 (by decide) (by decide) 430000 (by decide) 800000)

private theorem thresholdSize (n s : ℕ)
    (low : 2305843009213693951 - 12148001992 ≤ n) (high : n ≤ 800000 * s) :
    2882303746333 ≤ s := by omega

/-- An explicit number of nonzero scales and distinct original affine
targets. The set of targets may depend on the scale. -/
theorem distinct :
    115292150460684698 ≤ (many 420 A B 800000).card ∧
    ∀ u ∈ many 420 A B 800000, ∃ hu : u ≠ 0,
      2882303746333 ≤ (Finset.univ.filter fun t : SetupCost.Target A B =>
        0 < ECDLP109.count 7 (IntervalTarget.query 420 u hu t).input).card := by
  constructor
  · exact (show ∀ n : ℕ, 2305843009213693951 - 1 ≤ 20*n →
      115292150460684698 ≤ n from by omega) _ frequency
  intro u hu
  obtain ⟨mem,hit⟩ := Finset.mem_filter.mp hu
  have ok := (Finset.mem_erase.mp mem).1
  exact ⟨ok, (thresholdSize _ _ ordersP61.1 hit).trans_eq (supportEq 420 A B u ok)⟩

end IntervalDensity.P61
#print axioms IntervalDensity.P61.populationBudget
#print axioms IntervalDensity.P61.mean
#print axioms IntervalDensity.P61.density
#print axioms IntervalDensity.P61.frequency
#print axioms IntervalDensity.P61.distinct
