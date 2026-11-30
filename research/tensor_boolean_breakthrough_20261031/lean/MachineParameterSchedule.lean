import MachinePositiveSuccess
import ECDLPv2.L116_Main

namespace TensorBoundaryBounds

open Classical in
theorem lattice_budget_quarter
    {ι : Type*} [Fintype ι] [DecidableEq ι]
    (I : Finset ι) (D : ι → ℕ)
    (hD : ∀ i ∈ I, 4 * I.card ≤ D i) :
    (((∑ i ∈ I, (1 : ℚ) / D i) : ℚ) : ℝ) ≤ 1 / 4 := by
  by_cases empty : I.card = 0
  · have : I = ∅ := Finset.card_eq_zero.mp empty
    simp [this]
  · have cardPositive : 0 < I.card := Nat.pos_of_ne_zero empty
    have each : ∀ i ∈ I, (1 : ℚ) / D i ≤ 1 / (4 * I.card) := by
      intro i hi
      apply one_div_le_one_div_of_le
      · exact_mod_cast Nat.mul_pos (by norm_num : 0 < 4) cardPositive
      · exact_mod_cast hD i hi
    have sumBound : (∑ i ∈ I, (1 : ℚ) / D i) ≤ 1 / 4 := by
      calc
        (∑ i ∈ I, (1 : ℚ) / D i) ≤
            ∑ i ∈ I, (1 : ℚ) / (4 * I.card) :=
          Finset.sum_le_sum each
        _ = 1 / 4 := by
          simp only [Finset.sum_const, nsmul_eq_mul]
          field_simp
    simpa using (Rat.cast_le (K := ℝ)).2 sumBound

theorem explicit_normalized_budget
    (B s ν0 : ℕ)
    {ι : Type*} [Fintype ι] [DecidableEq ι]
    (I : Finset ι) (D : ι → ℕ)
    (ν0Positive : 0 < ν0)
    (enoughSamples : 4 * (I.card * (2 * B)) ≤ ν0)
    (enoughGenerators : ∀ i ∈ I, 4 * I.card ≤ D i)
    (enoughSlack : 4 ≤ s) :
    Real.exp (-(((2 * B + s : ℕ) : ℝ) / 4)) +
      ((I.card * (2 * B) : ℕ) : ℝ) / ν0 +
      (((∑ i ∈ I, (1 : ℚ) / D i) : ℚ) : ℝ) < 1 := by
  have exponentAtLeastOne :
      (1 : ℝ) ≤ ((2 * B + s : ℕ) : ℝ) / 4 := by
    rw [le_div_iff₀ (by norm_num : (0 : ℝ) < 4)]
    norm_num
    exact_mod_cast (show 4 ≤ 2 * B + s by omega)
  have exponentialBound :
      Real.exp (-(((2 * B + s : ℕ) : ℝ) / 4)) < 1 / 2 := by
    exact (Real.exp_le_exp.mpr (neg_le_neg exponentAtLeastOne)).trans_lt
      Real.exp_neg_one_lt_half
  have sampleBound :
      ((I.card * (2 * B) : ℕ) : ℝ) / ν0 ≤ 1 / 4 := by
    have h : (4 : ℝ) * (I.card * (2 * B) : ℕ) ≤ ν0 := by
      exact_mod_cast enoughSamples
    have hν : (0 : ℝ) < ν0 := by exact_mod_cast ν0Positive
    rw [div_le_iff₀ hν]
    nlinarith
  have latticeBound := lattice_budget_quarter I D enoughGenerators
  linarith

theorem prime_power_schedule_data
    {ι : Type*} [Fintype ι] [DecidableEq ι]
    (q ℓ v : ι → ℕ) (hq0 : ∀ i, q i ≠ 0)
    (hpow : ∀ i, q i = ℓ i ^ v i)
    (hprime : ∀ i, (ℓ i).Prime)
    (K : ∀ i, AddSubgroup (Fin 4 → ZMod (q i)))
    (I : Finset ι) (B s ν0 : ℕ) (ν0Positive : 0 < ν0)
    (enoughSlack : 4 ≤ s)
    (enoughSamples : 4 * (I.card * (2 * B)) ≤ ν0)
    (largePrimePowers : ∀ i ∈ I, 8 * I.card ≤ ℓ i ^ (s - 3)) :
    let D := fun i => ℓ i ^ (s - 3) / 2
    (∀ i ∈ I, 0 < D i) ∧
    (∀ i ∈ I, haveI : NeZero (q i) := ⟨hq0 i⟩;
      ECDLP.L114.GenBound (q i) (K i) s (D i)) ∧
    Real.exp (-(((2 * B + s : ℕ) : ℝ) / 4)) +
      ((I.card * (2 * B) : ℕ) : ℝ) / ν0 +
      (((∑ i ∈ I, (1 : ℚ) / D i) : ℚ) : ℝ) < 1 := by
  dsimp only
  let D := fun i => ℓ i ^ (s - 3) / 2
  have quarterD : ∀ i ∈ I, 4 * I.card ≤ D i := by
    intro i hi
    have large := largePrimePowers i hi
    dsimp only [D]
    omega
  have positiveD : ∀ i ∈ I, 0 < D i := by
    intro i hi
    have cardPositive : 0 < I.card := Finset.card_pos.mpr ⟨i, hi⟩
    have := quarterD i hi
    omega
  have generation : ∀ i ∈ I, haveI : NeZero (q i) := ⟨hq0 i⟩;
      ECDLP.L114.GenBound (q i) (K i) s (D i) := by
    intro i hi
    letI : NeZero (q i) := ⟨hq0 i⟩
    letI : Fact (ℓ i).Prime := ⟨hprime i⟩
    exact ECDLP.L116.genBound_primePow (hpow i) (K i) s
  refine ⟨positiveD, generation, ?_⟩
  exact explicit_normalized_budget B s ν0 I D ν0Positive enoughSamples
    quarterD enoughSlack

open Classical in
/-- The checked prime-power generator bound and three explicit quarter-budget
conditions imply an actual successful machine round. -/
theorem machineRoundSpec_scheduled_positive_success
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
    (enoughSlack : 4 ≤ s)
    (enoughSamples :
      4 * (I.card * (2 * sInf {B | p ≤ B ^ (n + 1)})) ≤ ν0)
    (largePrimePowers : ∀ i ∈ I, 8 * I.card ≤ ℓ i ^ (s - 3))
    (c : ℝ) (cNonnegative : 0 ≤ c) (cAtMostOne : c ≤ 1)
    (coverage : c * Fintype.card (ECDLP.L51.Wc p a b).toAffine.Point ≤
      (((decompositionCoverage (ECDLP.L51.Wc p a b).toAffine
        (fun x => x ∈ T ∧ x ≠ (T.card : ZMod p)) n).filter
        (fun R => R ≠ 0)).card : ℝ))
    (enoughDraws :
      2 * (((2 * sInf {B | p ≤ B ^ (n + 1)} + s : ℕ) : ℝ)) ≤
        c * draws) :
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
  let D := fun i => ℓ i ^ (s - 3) / 2
  have schedule := prime_power_schedule_data q ℓ v hq0 hpow hprime
    (fun i => (ECDLP.L114.evL ![H1, H2, P, Q] hN (hqM i)).ker)
    I (sInf {B | p ≤ B ^ (n + 1)}) s ν0 ν0Positive enoughSlack
    enoughSamples largePrimePowers
  dsimp only at schedule
  obtain ⟨hD, hGen, normalizedBound⟩ := schedule
  exact machineRoundSpec_positive_success hp2 n a b a_lt b_lt T cardBelow
    minimalRoot rootCovers memberBound nonsingular H1 H2 P Q hN hsurj
    q ℓ v hq0 hpow hprime hqM hcop I ν0 ν0Positive hbig D hD hGen
    c cNonnegative cAtMostOne coverage enoughDraws normalizedBound

end TensorBoundaryBounds
