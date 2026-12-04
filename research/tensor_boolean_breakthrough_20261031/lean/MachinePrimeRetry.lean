import MachinePrimeHowell

/-!
# Finite retry amplification for the prime-order machine round

The machine proof counts a finite set of one-round seeds.  This file keeps the
probabilistic boundary explicit: a strict half-failure count gives at least
half successful seeds, and fresh independent retries then have the exact
geometric tail already proved for finite rejection sampling.
-/

namespace TensorBoundaryBounds

open scoped BigOperators

/-- A strict half-failure bound and an exact partition imply that at least half
of the finite one-round seed space is successful. -/
theorem half_success_density_of_partition
    (total failed successful : ℕ)
    (partition : failed + successful = total)
    (failureBelowHalf : (failed : ℝ) < (total : ℝ) / 2) :
    total ≤ 2 * successful := by
  have twiceFailedBelow : 2 * failed < total := by
    exact_mod_cast (show (2 : ℝ) * failed < total by linarith)
  omega

/-- A finite seed space with success density at least one half has the exact
independent-retry geometric tail and expected retry count at most two. -/
theorem half_density_retry_tail
    (total successful : ℕ) (totalPositive : 0 < total)
    (successfulLe : successful ≤ total)
    (halfDensity : total ≤ 2 * successful) :
    HasSum
        (fun failures : ℕ =>
          (1 - (successful : ℝ) / (total : ℝ)) ^ failures)
        ((total : ℝ) / (successful : ℝ)) ∧
      (total : ℝ) / (successful : ℝ) ≤ 2 := by
  have successfulPositive : 0 < successful := by omega
  exact ⟨rejectionTrialTailHasSum total successful successfulPositive successfulLe,
    rejectionTrialExpectation_le total successful 2 successfulPositive halfDensity⟩

/-- The prime-power lattice failure budget is at most one eighth when every
denominator is at least eight times the number of selected factors. -/
theorem lattice_budget_eighth
    {ι : Type*} [Fintype ι] [DecidableEq ι]
    (I : Finset ι) (D : ι → ℕ)
    (hD : ∀ i ∈ I, 8 * I.card ≤ D i) :
    (((∑ i ∈ I, (1 : ℚ) / D i) : ℚ) : ℝ) ≤ 1 / 8 := by
  by_cases empty : I.card = 0
  · have : I = ∅ := Finset.card_eq_zero.mp empty
    simp [this]
  · have cardPositive : 0 < I.card := Nat.pos_of_ne_zero empty
    have each : ∀ i ∈ I, (1 : ℚ) / D i ≤ 1 / (8 * I.card) := by
      intro i hi
      apply one_div_le_one_div_of_le
      · exact_mod_cast Nat.mul_pos (by norm_num : 0 < 8) cardPositive
      · exact_mod_cast hD i hi
    have sumBound : (∑ i ∈ I, (1 : ℚ) / D i) ≤ 1 / 8 := by
      calc
        (∑ i ∈ I, (1 : ℚ) / D i) ≤
            ∑ i ∈ I, (1 : ℚ) / (8 * I.card) :=
          Finset.sum_le_sum each
        _ = 1 / 8 := by
          simp only [Finset.sum_const, nsmul_eq_mul]
          field_simp
    simpa using (Rat.cast_le (K := ℝ)).2 sumBound

/-- Stronger explicit schedule conditions put the three-event machine failure
budget strictly below one half. -/
theorem explicit_half_failure_budget
    (B s ν0 : ℕ)
    {ι : Type*} [Fintype ι] [DecidableEq ι]
    (I : Finset ι) (D : ι → ℕ)
    (ν0Positive : 0 < ν0)
    (enoughSamples : 8 * (I.card * (2 * B)) ≤ ν0)
    (enoughGenerators : ∀ i ∈ I, 8 * I.card ≤ D i)
    (enoughSlack : 8 ≤ s) :
    Real.exp (-(((2 * B + s : ℕ) : ℝ) / 4)) +
      ((I.card * (2 * B) : ℕ) : ℝ) / ν0 +
      (((∑ i ∈ I, (1 : ℚ) / D i) : ℚ) : ℝ) < 1 / 2 := by
  have exponentAtLeastTwo :
      (2 : ℝ) ≤ ((2 * B + s : ℕ) : ℝ) / 4 := by
    rw [le_div_iff₀ (by norm_num : (0 : ℝ) < 4)]
    norm_num
    exact_mod_cast (show 8 ≤ 2 * B + s by omega)
  have expNegTwoLtQuarter : Real.exp (-2) < (1 : ℝ) / 4 := by
    rw [show (-2 : ℝ) = -1 + -1 by norm_num, Real.exp_add]
    have h := Real.exp_neg_one_lt_half
    have hpos := Real.exp_pos (-1)
    nlinarith
  have exponentialBound :
      Real.exp (-(((2 * B + s : ℕ) : ℝ) / 4)) < 1 / 4 := by
    exact (Real.exp_le_exp.mpr (neg_le_neg exponentAtLeastTwo)).trans_lt
      expNegTwoLtQuarter
  have sampleBound :
      ((I.card * (2 * B) : ℕ) : ℝ) / ν0 ≤ 1 / 8 := by
    have h : (8 : ℝ) * (I.card * (2 * B) : ℕ) ≤ ν0 := by
      exact_mod_cast enoughSamples
    have hν : (0 : ℝ) < ν0 := by exact_mod_cast ν0Positive
    rw [div_le_iff₀ hν]
    nlinarith
  have latticeBound := lattice_budget_eighth I D enoughGenerators
  linarith

/-- The checked prime-power generator theorem plus the stronger eighth-budget
conditions provide a strict one-half normalized failure budget. -/
theorem prime_power_half_schedule_data
    {ι : Type*} [Fintype ι] [DecidableEq ι]
    (q ℓ v : ι → ℕ) (hq0 : ∀ i, q i ≠ 0)
    (hpow : ∀ i, q i = ℓ i ^ v i)
    (hprime : ∀ i, (ℓ i).Prime)
    (K : ∀ i, AddSubgroup (Fin 4 → ZMod (q i)))
    (I : Finset ι) (B s ν0 : ℕ) (ν0Positive : 0 < ν0)
    (enoughSlack : 8 ≤ s)
    (enoughSamples : 8 * (I.card * (2 * B)) ≤ ν0)
    (largePrimePowers : ∀ i ∈ I, 16 * I.card ≤ ℓ i ^ (s - 3)) :
    let D := fun i => ℓ i ^ (s - 3) / 2
    (∀ i ∈ I, 0 < D i) ∧
    (∀ i ∈ I, haveI : NeZero (q i) := ⟨hq0 i⟩;
      ECDLP.L114.GenBound (q i) (K i) s (D i)) ∧
    Real.exp (-(((2 * B + s : ℕ) : ℝ) / 4)) +
      ((I.card * (2 * B) : ℕ) : ℝ) / ν0 +
      (((∑ i ∈ I, (1 : ℚ) / D i) : ℚ) : ℝ) < 1 / 2 := by
  dsimp only
  let D := fun i => ℓ i ^ (s - 3) / 2
  have eighthD : ∀ i ∈ I, 8 * I.card ≤ D i := by
    intro i hi
    have large := largePrimePowers i hi
    dsimp only [D]
    omega
  have positiveD : ∀ i ∈ I, 0 < D i := by
    intro i hi
    have cardPositive : 0 < I.card := Finset.card_pos.mpr ⟨i, hi⟩
    have := eighthD i hi
    omega
  have generation : ∀ i ∈ I, haveI : NeZero (q i) := ⟨hq0 i⟩;
      ECDLP.L114.GenBound (q i) (K i) s (D i) := by
    intro i hi
    letI : NeZero (q i) := ⟨hq0 i⟩
    letI : Fact (ℓ i).Prime := ⟨hprime i⟩
    exact ECDLP.L116.genBound_primePow (hpow i) (K i) s
  refine ⟨positiveD, generation, ?_⟩
  exact explicit_half_failure_budget B s ν0 I D ν0Positive enoughSamples
    eighthD enoughSlack

open Classical in
/-- Every prime-order trial whose generated local relation lattice is good is
mapped by the executable Howell solver and checked final phase to a correct
discrete logarithm.  This is the pointwise correctness bridge used by the
successful-seed event below. -/
theorem machineRoundSpec_primeOrder_good_trial_output
    {p : ℕ} [Fact p.Prime] (n a b : ℕ)
    (nonsingular : (ECDLP.L51.Wc p a b).Δ ≠ 0)
    {N s draws : ℕ} [Fact N.Prime] [NeZero N] [NeZero draws]
    (H1 H2 P Q : (ECDLP.L51.Wc p a b).toAffine.Point)
    (hN : ∀ R : (ECDLP.L51.Wc p a b).toAffine.Point, N • R = 0)
    (d : ℤ) (hQ : Q = d • P) (ν : ℤ)
    (tags : Fin draws → (Fin 4 → ZMod N)) :
    let q : Fin 1 → ℕ := fun _ => N
    let hqM : ∀ i, q i * ECDLP.L114.cofac q i = N := by
      intro i
      fin_cases i
      simp [q, ECDLP.L114.cofac]
    let V : Fin 4 → (ECDLP.L51.Wc p a b).toAffine.Point := ![H1, H2, P, Q]
    let R := machineRoundSpec (N := N) (s := s) (draws := draws)
      n a b V hN nonsingular
    (∀ i : Fin 1,
      ECDLP.L114.GoodAt H1 H2 P Q hN R q i (hqM i) ν tags) →
    let μ : Fin 1 → Fin s → Fin 4 → ZMod N := fun i =>
      ECDLP.L114.combHom
        (ECDLP.L114.rho (Dvd.intro _ (hqM i)))
        (ECDLP.L114.kerMat (q i)
          (R.Ttop (ECDLP.L114.trans (ECDLP.L114.evG V hN) R.Orc
            (R.shift ν) [] draws tags))
          (R.Rint (ECDLP.L114.trans (ECDLP.L114.evG V hN) R.Orc
            (R.shift ν) [] draws tags)) ν)
        (fun r => tags (R.pos
          (ECDLP.L114.trans (ECDLP.L114.evG V hN) R.Orc
            (R.shift ν) [] draws tags) r))
    let res : Fin 1 → Option ℤ := fun i => PrimeHowell.primeHowell (μ i)
    ∃ o, ECDLP.L114.runFinal q P Q res = some o ∧ o • P = Q := by
  dsimp only
  let q : Fin 1 → ℕ := fun _ => N
  let hqM : ∀ i, q i * ECDLP.L114.cofac q i = N := by
    intro i
    fin_cases i
    simp [q, ECDLP.L114.cofac]
  let V : Fin 4 → (ECDLP.L51.Wc p a b).toAffine.Point := ![H1, H2, P, Q]
  let R := machineRoundSpec (N := N) (s := s) (draws := draws)
    n a b V hN nonsingular
  intro hGood
  let μ : Fin 1 → Fin s → Fin 4 → ZMod N := fun i =>
    ECDLP.L114.combHom
      (ECDLP.L114.rho (Dvd.intro _ (hqM i)))
      (ECDLP.L114.kerMat (q i)
        (R.Ttop (ECDLP.L114.trans (ECDLP.L114.evG V hN) R.Orc
          (R.shift ν) [] draws tags))
        (R.Rint (ECDLP.L114.trans (ECDLP.L114.evG V hN) R.Orc
          (R.shift ν) [] draws tags)) ν)
      (fun r => tags (R.pos
        (ECDLP.L114.trans (ECDLP.L114.evG V hN) R.Orc
          (R.shift ν) [] draws tags) r))
  let res : Fin 1 → Option ℤ := fun i => PrimeHowell.primeHowell (μ i)
  have hq0 : ∀ i, q i ≠ 0 := fun _ => (Fact.out : N.Prime).ne_zero
  have hpair : Pairwise (Function.onFun Nat.Coprime q) := by
    intro i j hij
    exact (hij (Subsingleton.elim i j)).elim
  have hNprod : N = ∏ j, q j := by simp [q]
  exact ECDLP.L114.round_output H1 H2 P Q hN R q hq0 hpair hNprod
    hqM d hQ ν tags (Finset.univ : Finset (Fin 1))
    (fun i hi => hGood i) res
    (fun i hi => PrimeHowell.primeHowell_spec (μ i))
    (fun i hi => (hi (Finset.mem_univ i)).elim)

open Classical in
/-- Membership in the successful-seed event used by
`machineRoundSpec_primeOrder_retry_bound` entails a verified final output for
that same trial. -/
theorem machineRoundSpec_primeOrder_successful_trial_output
    {p : ℕ} [Fact p.Prime] (n a b : ℕ)
    (nonsingular : (ECDLP.L51.Wc p a b).Δ ≠ 0)
    {N s draws : ℕ} [Fact N.Prime] [NeZero N] [NeZero draws]
    (H1 H2 P Q : (ECDLP.L51.Wc p a b).toAffine.Point)
    (hN : ∀ R : (ECDLP.L51.Wc p a b).toAffine.Point, N • R = 0)
    (d : ℤ) (hQ : Q = d • P)
    (pair : ℕ × (Fin draws → (Fin 4 → ZMod N))) :
    let B := sInf {B | p ≤ B ^ (n + 1)}
    let q : Fin 1 → ℕ := fun _ => N
    let hqM : ∀ i, q i * ECDLP.L114.cofac q i = N := by
      intro i
      fin_cases i
      simp [q, ECDLP.L114.cofac]
    let V : Fin 4 → (ECDLP.L51.Wc p a b).toAffine.Point := ![H1, H2, P, Q]
    let R := machineRoundSpec (N := N) (s := s) (draws := draws)
      n a b V hN nonsingular
    let Ω := Fin draws → (Fin 4 → ZMod N)
    let sample : Finset (ℕ × Ω) :=
      Finset.range (16 * B) ×ˢ (Finset.univ : Finset Ω)
    let failure : ℕ × Ω → Prop := fun trial =>
      ¬ R.Acc (ECDLP.L114.trans (ECDLP.L114.evG V hN) R.Orc
          (R.shift trial.1) [] draws trial.2) ∨
      (∃ l ∈ (Finset.univ : Finset (Fin 1)).image q, (l : ℤ) ∣
        (R.Ttop (ECDLP.L114.trans (ECDLP.L114.evG V hN) R.Orc
            (R.shift trial.1) [] draws trial.2) -
          Matrix.scalar (Fin (2 * B)) (trial.1 : ℤ)).det) ∨
      ∃ i ∈ (Finset.univ : Finset (Fin 1)),
        ¬ ECDLP.L114.GoodAt H1 H2 P Q hN R q i (hqM i)
          (trial.1 : ℤ) trial.2
    let successful := sample.filter (fun trial => ¬ failure trial)
    pair ∈ successful →
    let μ : Fin 1 → Fin s → Fin 4 → ZMod N := fun i =>
      ECDLP.L114.combHom
        (ECDLP.L114.rho (Dvd.intro _ (hqM i)))
        (ECDLP.L114.kerMat (q i)
          (R.Ttop (ECDLP.L114.trans (ECDLP.L114.evG V hN) R.Orc
            (R.shift pair.1) [] draws pair.2))
          (R.Rint (ECDLP.L114.trans (ECDLP.L114.evG V hN) R.Orc
            (R.shift pair.1) [] draws pair.2)) (pair.1 : ℤ))
        (fun r => pair.2 (R.pos
          (ECDLP.L114.trans (ECDLP.L114.evG V hN) R.Orc
            (R.shift pair.1) [] draws pair.2) r))
    let res : Fin 1 → Option ℤ := fun i => PrimeHowell.primeHowell (μ i)
    ∃ o, ECDLP.L114.runFinal q P Q res = some o ∧ o • P = Q := by
  dsimp only
  let B := sInf {B | p ≤ B ^ (n + 1)}
  let q : Fin 1 → ℕ := fun _ => N
  let hqM : ∀ i, q i * ECDLP.L114.cofac q i = N := by
    intro i
    fin_cases i
    simp [q, ECDLP.L114.cofac]
  let V : Fin 4 → (ECDLP.L51.Wc p a b).toAffine.Point := ![H1, H2, P, Q]
  let R := machineRoundSpec (N := N) (s := s) (draws := draws)
    n a b V hN nonsingular
  let Ω := Fin draws → (Fin 4 → ZMod N)
  let sample : Finset (ℕ × Ω) :=
    Finset.range (16 * B) ×ˢ (Finset.univ : Finset Ω)
  let failure : ℕ × Ω → Prop := fun trial =>
    ¬ R.Acc (ECDLP.L114.trans (ECDLP.L114.evG V hN) R.Orc
        (R.shift trial.1) [] draws trial.2) ∨
    (∃ l ∈ (Finset.univ : Finset (Fin 1)).image q, (l : ℤ) ∣
      (R.Ttop (ECDLP.L114.trans (ECDLP.L114.evG V hN) R.Orc
          (R.shift trial.1) [] draws trial.2) -
        Matrix.scalar (Fin (2 * B)) (trial.1 : ℤ)).det) ∨
    ∃ i ∈ (Finset.univ : Finset (Fin 1)),
      ¬ ECDLP.L114.GoodAt H1 H2 P Q hN R q i (hqM i)
        (trial.1 : ℤ) trial.2
  let successful := sample.filter (fun trial => ¬ failure trial)
  intro pairSuccessful
  have notFailure : ¬ failure pair := (Finset.mem_filter.mp pairSuccessful).2
  have hGood : ∀ i : Fin 1,
      ECDLP.L114.GoodAt H1 H2 P Q hN R q i (hqM i)
        (pair.1 : ℤ) pair.2 := by
    intro i
    by_contra notGood
    exact notFailure (Or.inr (Or.inr ⟨i, Finset.mem_univ i, notGood⟩))
  exact machineRoundSpec_primeOrder_good_trial_output n a b nonsingular
    H1 H2 P Q hN d hQ (pair.1 : ℤ) pair.2 hGood

open Classical in
/-- For the prime-order singleton schedule, the stronger explicit parameter
conditions make at least half of the actual finite machine-round seeds avoid
all three checked failure events.  Fresh independent retries therefore have
the displayed exact geometric tail and expected retry count at most two. -/
theorem machineRoundSpec_primeOrder_retry_bound
    {p : ℕ} [Fact p.Prime] (hp2 : p ≠ 2) (n a b : ℕ)
    (a_lt : a < p) (b_lt : b < p)
    (T : Finset (ZMod p))
    (cardBelow : T.card < p)
    (minimalRoot : (T.card - 1) ^ (n + 1) < p)
    (rootCovers : p ≤ T.card ^ (n + 1))
    (memberBound : ∀ x ∈ T, x.val ≤ T.card)
    (nonsingular : (ECDLP.L51.Wc p a b).Δ ≠ 0)
    {N s draws : ℕ} [Fact N.Prime] [NeZero N] [NeZero draws]
    (H1 H2 P Q : (ECDLP.L51.Wc p a b).toAffine.Point)
    (hN : ∀ R : (ECDLP.L51.Wc p a b).toAffine.Point, N • R = 0)
    (hsurj : Function.Surjective (ECDLP.L114.evG ![H1, H2, P, Q] hN))
    (enoughSlack : 8 ≤ s)
    (largeOrder :
      16 * sInf {B | p ≤ B ^ (n + 1)} ≤ N)
    (c : ℝ) (cNonnegative : 0 ≤ c) (cAtMostOne : c ≤ 1)
    (coverage : c * Fintype.card (ECDLP.L51.Wc p a b).toAffine.Point ≤
      (((decompositionCoverage (ECDLP.L51.Wc p a b).toAffine
        (fun x => x ∈ T ∧ x ≠ (T.card : ZMod p)) n).filter
        (fun R => R ≠ 0)).card : ℝ))
    (enoughDraws :
      2 * (((2 * sInf {B | p ≤ B ^ (n + 1)} + s : ℕ) : ℝ)) ≤
        c * draws) :
    let B := sInf {B | p ≤ B ^ (n + 1)}
    let q : Fin 1 → ℕ := fun _ => N
    let hqM : ∀ i, q i * ECDLP.L114.cofac q i = N := by
      intro i
      fin_cases i
      simp [q, ECDLP.L114.cofac]
    let V : Fin 4 → (ECDLP.L51.Wc p a b).toAffine.Point := ![H1, H2, P, Q]
    let R := machineRoundSpec (N := N) (s := s) (draws := draws)
      n a b V hN nonsingular
    let Ω := Fin draws → (Fin 4 → ZMod N)
    let sample : Finset (ℕ × Ω) :=
      Finset.range (16 * B) ×ˢ (Finset.univ : Finset Ω)
    let failure : ℕ × Ω → Prop := fun pair =>
      ¬ R.Acc (ECDLP.L114.trans (ECDLP.L114.evG V hN) R.Orc
          (R.shift pair.1) [] draws pair.2) ∨
      (∃ l ∈ (Finset.univ : Finset (Fin 1)).image q, (l : ℤ) ∣
        (R.Ttop (ECDLP.L114.trans (ECDLP.L114.evG V hN) R.Orc
            (R.shift pair.1) [] draws pair.2) -
          Matrix.scalar (Fin (2 * B)) (pair.1 : ℤ)).det) ∨
      ∃ i ∈ (Finset.univ : Finset (Fin 1)),
        ¬ ECDLP.L114.GoodAt H1 H2 P Q hN R q i (hqM i)
          (pair.1 : ℤ) pair.2
    let successful := sample.filter (fun pair => ¬ failure pair)
    sample.card ≤ 2 * successful.card ∧
      HasSum
        (fun failures : ℕ =>
          (1 - (successful.card : ℝ) / (sample.card : ℝ)) ^ failures)
        ((sample.card : ℝ) / (successful.card : ℝ)) ∧
      (sample.card : ℝ) / (successful.card : ℝ) ≤ 2 := by
  dsimp only
  let B := sInf {B | p ≤ B ^ (n + 1)}
  let q : Fin 1 → ℕ := fun _ => N
  let e : Fin 1 → ℕ := fun _ => 1
  let I : Finset (Fin 1) := Finset.univ
  let ν0 := 16 * B
  let hqM : ∀ i, q i * ECDLP.L114.cofac q i = N := by
    intro i
    fin_cases i
    simp [q, ECDLP.L114.cofac]
  let V : Fin 4 → (ECDLP.L51.Wc p a b).toAffine.Point := ![H1, H2, P, Q]
  let R := machineRoundSpec (N := N) (s := s) (draws := draws)
    n a b V hN nonsingular
  let Ω := Fin draws → (Fin 4 → ZMod N)
  let sample : Finset (ℕ × Ω) :=
    Finset.range ν0 ×ˢ (Finset.univ : Finset Ω)
  let failure : ℕ × Ω → Prop := fun pair =>
    ¬ R.Acc (ECDLP.L114.trans (ECDLP.L114.evG V hN) R.Orc
        (R.shift pair.1) [] draws pair.2) ∨
    (∃ l ∈ I.image q, (l : ℤ) ∣
      (R.Ttop (ECDLP.L114.trans (ECDLP.L114.evG V hN) R.Orc
          (R.shift pair.1) [] draws pair.2) -
        Matrix.scalar (Fin (2 * B)) (pair.1 : ℤ)).det) ∨
    ∃ i ∈ I, ¬ ECDLP.L114.GoodAt H1 H2 P Q hN R q i (hqM i)
      (pair.1 : ℤ) pair.2
  let failed := sample.filter failure
  let successful := sample.filter (fun pair => ¬ failure pair)
  have hq0 : ∀ i, q i ≠ 0 := fun _ => (Fact.out : N.Prime).ne_zero
  have hpow : ∀ i, q i = q i ^ e i := by
    intro i
    simp [e]
  have hprime : ∀ i, (q i).Prime := fun _ => Fact.out
  have hcop : ∀ i, Nat.Coprime (ECDLP.L114.cofac q i) (q i) := by
    intro i
    fin_cases i
    simp [q, ECDLP.L114.cofac]
  have rootPositive := machineRootBase_pos (p := p) n
  have ν0Positive : 0 < ν0 := by
    dsimp only [ν0]
    omega
  have hbig : ∀ i ∈ I, ν0 ≤ q i := by
    intro i hi
    simpa [ν0, q, B] using largeOrder
  have enoughSamples : 8 * (I.card * (2 * B)) ≤ ν0 := by
    simp [I, ν0]
    omega
  have largePrimePowers : ∀ i ∈ I, 16 * I.card ≤ q i ^ (s - 3) := by
    intro i hi
    have sixteenLe : 16 ≤ N := by
      have : 16 ≤ 16 * B := by omega
      exact this.trans largeOrder
    have exponentNonzero : s - 3 ≠ 0 := by omega
    have NlePower : N ≤ N ^ (s - 3) :=
      le_self_pow (by omega) exponentNonzero
    simpa [I, q] using sixteenLe.trans NlePower
  have schedule := prime_power_half_schedule_data q q e hq0 hpow hprime
    (fun i => (ECDLP.L114.evL ![H1, H2, P, Q] hN (hqM i)).ker)
    I B s ν0 ν0Positive enoughSlack enoughSamples largePrimePowers
  dsimp only at schedule
  let D := fun i => q i ^ (s - 3) / 2
  obtain ⟨hD, hGen, normalizedHalf⟩ := schedule
  have normalizedHalfD :
      Real.exp (-(((2 * B + s : ℕ) : ℝ) / 4)) +
        ((I.card * (2 * B) : ℕ) : ℝ) / ν0 +
        (((∑ i ∈ I, (1 : ℚ) / D i) : ℚ) : ℝ) < 1 / 2 := by
    simpa only [D] using normalizedHalf
  have failureBound := machineRoundSpec_total_failure_bound hp2 n a b a_lt b_lt T
    cardBelow minimalRoot rootCovers memberBound nonsingular H1 H2 P Q hN
    hsurj q q e hq0 hpow hprime hqM hcop I ν0 hbig D hD hGen c
    cNonnegative cAtMostOne coverage enoughDraws
  dsimp only at failureBound
  have failureBound' :
      (failed.card : ℝ) ≤
        (ν0 * Fintype.card Ω : ℕ) /
            Real.exp (((2 * B + s : ℕ) : ℝ) / 4) +
          ((((I.card * (2 * B)) * Fintype.card Ω : ℕ) : ℚ) : ℝ) +
          (((∑ i ∈ I, (1 : ℚ) / D i) *
            (ν0 * Fintype.card Ω)) : ℚ) := by
    simpa only [failed, sample, failure, V, R, Ω, B, I, ν0,
      Fintype.card_fun, Fintype.card_fin] using failureBound
  have omegaPositive : 0 < Fintype.card Ω := Fintype.card_pos
  have totalPositive : 0 < ν0 * Fintype.card Ω :=
    Nat.mul_pos ν0Positive omegaPositive
  have totalPositiveReal : (0 : ℝ) < ν0 * Fintype.card Ω := by
    exact_mod_cast totalPositive
  have budgetIdentity := normalized_machine_budget ν0 (Fintype.card Ω)
    I.card (2 * B) (∑ i ∈ I, (1 : ℚ) / D i)
    (((2 * B + s : ℕ) : ℝ) / 4) ν0Positive omegaPositive
  have failedBelowHalf :
      (failed.card : ℝ) < (ν0 * Fintype.card Ω : ℕ) / 2 := by
    calc
      (failed.card : ℝ) ≤
          (ν0 * Fintype.card Ω : ℕ) /
              Real.exp (((2 * B + s : ℕ) : ℝ) / 4) +
            ((((I.card * (2 * B)) * Fintype.card Ω : ℕ) : ℚ) : ℝ) +
            (((∑ i ∈ I, (1 : ℚ) / D i) *
              (ν0 * Fintype.card Ω)) : ℚ) := failureBound'
      _ = (ν0 * Fintype.card Ω : ℕ) *
          (Real.exp (-(((2 * B + s : ℕ) : ℝ) / 4)) +
            ((I.card * (2 * B) : ℕ) : ℝ) / ν0 +
            (((∑ i ∈ I, (1 : ℚ) / D i) : ℚ) : ℝ)) := budgetIdentity
      _ < (ν0 * Fintype.card Ω : ℕ) / 2 := by
        have h := mul_lt_mul_of_pos_left normalizedHalfD totalPositiveReal
        simpa only [Nat.cast_mul, div_eq_mul_inv, one_mul] using h
  have sampleCard : sample.card = ν0 * Fintype.card Ω := by
    simp [sample]
  have partition : failed.card + successful.card = sample.card := by
    simpa only [failed, successful] using
      sample.card_filter_add_card_filter_not failure
  have halfDensity : sample.card ≤ 2 * successful.card := by
    apply half_success_density_of_partition sample.card failed.card successful.card
      partition
    rwa [sampleCard]
  have successfulLe : successful.card ≤ sample.card :=
    Finset.card_le_card (Finset.filter_subset _ _)
  have retry := half_density_retry_tail sample.card successful.card
    (by rw [sampleCard]; exact totalPositive) successfulLe halfDensity
  exact ⟨halfDensity, retry⟩

end TensorBoundaryBounds
