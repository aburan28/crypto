import MachineFailureBound

namespace TensorBoundaryBounds

theorem strict_card_bound_of_normalized_failure
    (failed total : ℕ) (singular lattice exponent : ℝ)
    (totalPositive : 0 < total)
    (failureBound : (failed : ℝ) ≤
      total / Real.exp exponent + singular + lattice)
    (normalizedBound :
      1 / Real.exp exponent + singular / total + lattice / total < 1) :
    failed < total := by
  have totalPositiveReal : (0 : ℝ) < total := by exact_mod_cast totalPositive
  have budgetIdentity :
      (total : ℝ) / Real.exp exponent + singular + lattice =
        total * (1 / Real.exp exponent + singular / total + lattice / total) := by
    field_simp [ne_of_gt totalPositiveReal]
  have budgetBelow :
      (total : ℝ) / Real.exp exponent + singular + lattice < total := by
    rw [budgetIdentity]
    nlinarith
  exact_mod_cast failureBound.trans_lt budgetBelow

theorem exists_outside_of_real_card_bound
    {α : Type*} [Fintype α] [DecidableEq α]
    (failed : Finset α) (bound : ℝ)
    (failureBound : (failed.card : ℝ) ≤ bound)
    (boundBelow : bound < Fintype.card α) :
    ∃ x : α, x ∉ failed := by
  have cardBelow : failed.card < (Finset.univ : Finset α).card := by
    rw [Finset.card_univ]
    exact_mod_cast failureBound.trans_lt boundBelow
  obtain ⟨x, _, hx⟩ := Finset.exists_mem_notMem_of_card_lt_card cardBelow
  exact ⟨x, hx⟩

theorem normalized_machine_budget
    (ν0 omega blocks width : ℕ) (lattice : ℚ) (exponent : ℝ)
    (ν0Positive : 0 < ν0) (omegaPositive : 0 < omega) :
    (ν0 * omega : ℕ) / Real.exp exponent +
        ((((blocks * width) * omega : ℕ) : ℚ) : ℝ) +
        (((lattice * (ν0 * omega)) : ℚ) : ℝ) =
      (ν0 * omega : ℕ) *
        (Real.exp (-exponent) + (blocks * width : ℕ) / (ν0 : ℝ) + lattice) := by
  have hν : (ν0 : ℝ) ≠ 0 := by positivity
  have hω : (omega : ℝ) ≠ 0 := by positivity
  rw [Real.exp_neg]
  push_cast
  field_simp

open Classical in
/-- A normalized failure budget below one yields an actual planted shift and
tag tuple at which the machine round accepts, its planted block is nonsingular
at every selected large prime, and every local relation lattice is generated. -/
theorem machineRoundSpec_positive_success
    {p : ℕ} [Fact p.Prime] (hp2 : p ≠ 2) (n a b : ℕ)
    (a_lt : a < p) (b_lt : b < p)
    (T : Finset (ZMod p))
    (cardBelow : T.card < p)
    (minimalRoot : (T.card - 1) ^ (n + 1) < p)
    (rootCovers : p ≤ T.card ^ (n + 1))
    (memberBound : ∀ x ∈ T, x.val ≤ T.card)
    (nonsingular : (ECDLP.L51.Wc p a b).Δ ≠ 0)
    {N s draws : ℕ} [NeZero N] [NeZero draws]
    (H1 H2 P Q : (ECDLP.L51.Wc p a b).toAffine.Point)
    (hN : ∀ R : (ECDLP.L51.Wc p a b).toAffine.Point, N • R = 0)
    (hsurj : Function.Surjective (ECDLP.L114.evG ![H1, H2, P, Q] hN))
    {ι : Type*} [Fintype ι] [DecidableEq ι]
    (q ℓ v : ι → ℕ)
    (hq0 : ∀ i, q i ≠ 0)
    (hpow : ∀ i, q i = ℓ i ^ v i)
    (hprime : ∀ i, (ℓ i).Prime)
    (hqM : ∀ i, q i * ECDLP.L114.cofac q i = N)
    (hcop : ∀ i, Nat.Coprime (ECDLP.L114.cofac q i) (q i))
    (I : Finset ι) (ν0 : ℕ) (ν0Positive : 0 < ν0)
    (hbig : ∀ i ∈ I, ν0 ≤ ℓ i)
    (D : ι → ℕ) (hD : ∀ i ∈ I, 0 < D i)
    (hGen : ∀ i ∈ I, haveI : NeZero (q i) := ⟨hq0 i⟩;
      ECDLP.L114.GenBound (q i)
        (ECDLP.L114.evL ![H1, H2, P, Q] hN (hqM i)).ker s (D i))
    (c : ℝ) (cNonnegative : 0 ≤ c) (cAtMostOne : c ≤ 1)
    (coverage : c * Fintype.card (ECDLP.L51.Wc p a b).toAffine.Point ≤
      (((decompositionCoverage (ECDLP.L51.Wc p a b).toAffine
        (fun x => x ∈ T ∧ x ≠ (T.card : ZMod p)) n).filter
        (fun R => R ≠ 0)).card : ℝ))
    (enoughDraws :
      2 * (((2 * sInf {B | p ≤ B ^ (n + 1)} + s : ℕ) : ℝ)) ≤
        c * draws)
    (normalizedBound :
      Real.exp (-(((2 * sInf {B | p ≤ B ^ (n + 1)} + s : ℕ) : ℝ) / 4)) +
        ((I.card * (2 * sInf {B | p ≤ B ^ (n + 1)}) : ℕ) : ℝ) / ν0 +
        (((∑ i ∈ I, (1 : ℚ) / D i) : ℚ) : ℝ) < 1) :
    let V : Fin 4 → (ECDLP.L51.Wc p a b).toAffine.Point := ![H1, H2, P, Q]
    let R := machineRoundSpec (N := N) (s := s) (draws := draws)
      n a b V hN nonsingular
    let Ω := Fin draws → (Fin 4 → ZMod N)
    ∃ ν : ℕ, ν < ν0 ∧ ∃ tags : Ω,
      R.Acc (ECDLP.L114.trans (ECDLP.L114.evG V hN) R.Orc
        (R.shift ν) [] draws tags) ∧
      ¬ (∃ l ∈ I.image ℓ, (l : ℤ) ∣
        (R.Ttop (ECDLP.L114.trans (ECDLP.L114.evG V hN) R.Orc
            (R.shift ν) [] draws tags) -
          Matrix.scalar (Fin (2 * sInf {B | p ≤ B ^ (n + 1)}))
            (ν : ℤ)).det) ∧
      ∀ i ∈ I, ECDLP.L114.GoodAt H1 H2 P Q hN R q i (hqM i)
        (ν : ℤ) tags := by
  dsimp only
  let V : Fin 4 → (ECDLP.L51.Wc p a b).toAffine.Point := ![H1, H2, P, Q]
  let R := machineRoundSpec (N := N) (s := s) (draws := draws)
    n a b V hN nonsingular
  let Ω := Fin draws → (Fin 4 → ZMod N)
  let sample : Finset (ℕ × Ω) :=
    Finset.range ν0 ×ˢ (Finset.univ : Finset Ω)
  let failed : Finset (ℕ × Ω) := sample.filter (fun pair =>
    ¬ R.Acc (ECDLP.L114.trans (ECDLP.L114.evG V hN) R.Orc
        (R.shift pair.1) [] draws pair.2) ∨
    (∃ l ∈ I.image ℓ, (l : ℤ) ∣
      (R.Ttop (ECDLP.L114.trans (ECDLP.L114.evG V hN) R.Orc
          (R.shift pair.1) [] draws pair.2) -
        Matrix.scalar (Fin (2 * sInf {B | p ≤ B ^ (n + 1)}))
          (pair.1 : ℤ)).det) ∨
    ∃ i ∈ I, ¬ ECDLP.L114.GoodAt H1 H2 P Q hN R q i (hqM i)
      (pair.1 : ℤ) pair.2)
  have failureBound := machineRoundSpec_total_failure_bound hp2 n a b a_lt b_lt T
    cardBelow minimalRoot rootCovers memberBound nonsingular H1 H2 P Q hN
    hsurj q ℓ v hq0 hpow hprime hqM hcop I ν0 hbig D hD hGen c
    cNonnegative cAtMostOne coverage enoughDraws
  dsimp only at failureBound
  have failureBound' :
      (failed.card : ℝ) ≤
        (ν0 * Fintype.card Ω : ℕ) /
          Real.exp (((2 * sInf {B | p ≤ B ^ (n + 1)} + s : ℕ) : ℝ) / 4) +
        ((((I.card * (2 * sInf {B | p ≤ B ^ (n + 1)})) *
          Fintype.card Ω : ℕ) : ℚ) : ℝ) +
        (((∑ i ∈ I, (1 : ℚ) / D i) *
          (ν0 * Fintype.card Ω)) : ℚ) := by
    simpa only [failed, sample, V, R, Ω, Fintype.card_fun,
      Fintype.card_fin] using failureBound
  have omegaPositive : 0 < Fintype.card Ω := Fintype.card_pos
  have totalPositive : 0 < ν0 * Fintype.card Ω :=
    Nat.mul_pos ν0Positive omegaPositive
  have budgetIdentity := normalized_machine_budget ν0 (Fintype.card Ω)
    I.card (2 * sInf {B | p ≤ B ^ (n + 1)})
    (∑ i ∈ I, (1 : ℚ) / D i)
    (((2 * sInf {B | p ≤ B ^ (n + 1)} + s : ℕ) : ℝ) / 4)
    ν0Positive omegaPositive
  have totalPositiveReal : (0 : ℝ) < ν0 * Fintype.card Ω := by
    exact_mod_cast totalPositive
  have budgetBelow :
      (ν0 * Fintype.card Ω : ℕ) /
          Real.exp (((2 * sInf {B | p ≤ B ^ (n + 1)} + s : ℕ) : ℝ) / 4) +
        ((((I.card * (2 * sInf {B | p ≤ B ^ (n + 1)})) *
          Fintype.card Ω : ℕ) : ℚ) : ℝ) +
        (((∑ i ∈ I, (1 : ℚ) / D i) *
          (ν0 * Fintype.card Ω)) : ℚ) <
        (ν0 * Fintype.card Ω : ℕ) := by
    rw [budgetIdentity]
    simpa only [Nat.cast_mul, mul_one] using
      mul_lt_mul_of_pos_left normalizedBound totalPositiveReal
  have failedCardBelowTotal : failed.card < ν0 * Fintype.card Ω := by
    exact_mod_cast failureBound'.trans_lt budgetBelow
  have sampleCard : sample.card = ν0 * Fintype.card Ω := by
    simp [sample]
  have failedCardBelowSample : failed.card < sample.card := by
    rwa [sampleCard]
  obtain ⟨pair, pairInSample, pairNotFailed⟩ :=
    Finset.exists_mem_notMem_of_card_lt_card failedCardBelowSample
  have noFailure : ¬ (
      ¬ R.Acc (ECDLP.L114.trans (ECDLP.L114.evG V hN) R.Orc
          (R.shift pair.1) [] draws pair.2) ∨
      (∃ l ∈ I.image ℓ, (l : ℤ) ∣
        (R.Ttop (ECDLP.L114.trans (ECDLP.L114.evG V hN) R.Orc
            (R.shift pair.1) [] draws pair.2) -
          Matrix.scalar (Fin (2 * sInf {B | p ≤ B ^ (n + 1)}))
            (pair.1 : ℤ)).det) ∨
      ∃ i ∈ I, ¬ ECDLP.L114.GoodAt H1 H2 P Q hN R q i (hqM i)
        (pair.1 : ℤ) pair.2) := by
    simpa only [failed, Finset.mem_filter, pairInSample, true_and] using pairNotFailed
  have accepted : R.Acc (ECDLP.L114.trans (ECDLP.L114.evG V hN) R.Orc
      (R.shift pair.1) [] draws pair.2) := by
    by_contra rejected
    exact noFailure (Or.inl rejected)
  have notSingular : ¬ (∃ l ∈ I.image ℓ, (l : ℤ) ∣
      (R.Ttop (ECDLP.L114.trans (ECDLP.L114.evG V hN) R.Orc
          (R.shift pair.1) [] draws pair.2) -
        Matrix.scalar (Fin (2 * sInf {B | p ≤ B ^ (n + 1)}))
          (pair.1 : ℤ)).det) := by
    intro singular
    exact noFailure (Or.inr (Or.inl singular))
  have generated : ∀ i ∈ I,
      ECDLP.L114.GoodAt H1 H2 P Q hN R q i (hqM i)
        (pair.1 : ℤ) pair.2 := by
    intro i hi
    by_contra notGood
    exact noFailure (Or.inr (Or.inr ⟨i, hi, notGood⟩))
  refine ⟨pair.1, ?_, pair.2, accepted, notSingular, generated⟩
  simpa only [sample, Finset.mem_product, Finset.mem_range,
    Finset.mem_univ, and_true] using pairInSample

end TensorBoundaryBounds
