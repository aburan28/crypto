import MachineRoundBridge

namespace TensorBoundaryBounds

theorem failure_bound_of_round_and_cap
    (failed rejected total : ℕ) (singular lattice exponent : ℝ)
    (roundBound : (failed : ℝ) ≤ rejected + singular + lattice)
    (acceptanceCap : (rejected : ℝ) * Real.exp exponent ≤ total) :
    (failed : ℝ) ≤ total / Real.exp exponent + singular + lattice := by
  have expPositive : 0 < Real.exp exponent := Real.exp_pos exponent
  have rejectBound : (rejected : ℝ) ≤ total / Real.exp exponent := by
    rw [le_div_iff₀ expPositive]
    exact acceptanceCap
  linarith

theorem failure_bound_of_rat_round_and_cap
    (failed rejected total : ℕ) (singular lattice : ℚ) (exponent : ℝ)
    (roundBound : (failed : ℚ) ≤ rejected + singular + lattice)
    (acceptanceCap : (rejected : ℝ) * Real.exp exponent ≤ total) :
    (failed : ℝ) ≤ total / Real.exp exponent + singular + lattice := by
  have roundBoundReal :
      (failed : ℝ) ≤ rejected + (singular : ℝ) + (lattice : ℝ) := by
    exact_mod_cast roundBound
  exact failure_bound_of_round_and_cap failed rejected total
    singular lattice exponent roundBoundReal acceptanceCap

open Classical in
/-- Combine any rational round-failure bound using this exact rejection event
with the paired real-valued machine-acceptance cap. -/
theorem machineRoundSpec_total_failure_of_round_bound
    {p : ℕ} [Fact p.Prime] (hp2 : p ≠ 2) (n a b : ℕ)
    (a_lt : a < p) (b_lt : b < p)
    (T : Finset (ZMod p))
    (cardBelow : T.card < p)
    (minimalRoot : (T.card - 1) ^ (n + 1) < p)
    (rootCovers : p ≤ T.card ^ (n + 1))
    (memberBound : ∀ x ∈ T, x.val ≤ T.card)
    (nonsingular : (ECDLP.L51.Wc p a b).Δ ≠ 0)
    {N s draws : ℕ} [NeZero N] [NeZero draws]
    (V : Fin 4 → (ECDLP.L51.Wc p a b).toAffine.Point)
    (hN : ∀ R : (ECDLP.L51.Wc p a b).toAffine.Point, N • R = 0)
    {A : Type*} [AddCommGroup A] [Fintype A]
    (ev : A →+ (ECDLP.L51.Wc p a b).toAffine.Point)
    (evSurjective : Function.Surjective ev)
    (ν0 : ℕ)
    (c : ℝ) (cNonnegative : 0 ≤ c) (cAtMostOne : c ≤ 1)
    (coverage : c * Fintype.card (ECDLP.L51.Wc p a b).toAffine.Point ≤
      (((decompositionCoverage (ECDLP.L51.Wc p a b).toAffine
        (fun x => x ∈ T ∧ x ≠ (T.card : ZMod p)) n).filter
        (fun R => R ≠ 0)).card : ℝ))
    (enoughDraws :
      2 * (((2 * sInf {B | p ≤ B ^ (n + 1)} + s : ℕ) : ℝ)) ≤
        c * draws) :
    let R := machineRoundSpec (N := N) (s := s) (draws := draws)
      n a b V hN nonsingular
    let rejected :=
      (Finset.range ν0 ×ˢ (Finset.univ : Finset (Fin draws → A))).filter
        (fun pair => ¬ R.Acc
          (ECDLP.L114.trans ev (machineHistoryOracle n a b)
            (R.shift (pair.1 : ℤ)) [] draws pair.2))
    ∀ (failed : Finset (ℕ × (Fin draws → A))) (singular lattice : ℚ),
      (failed.card : ℚ) ≤ rejected.card + singular + lattice →
      (failed.card : ℝ) ≤
        (ν0 * Fintype.card A ^ draws : ℕ) /
          Real.exp (((2 * sInf {B | p ≤ B ^ (n + 1)} + s : ℕ) : ℝ) / 4) +
        singular + lattice := by
  dsimp only
  intro failed singular lattice roundBound
  let R := machineRoundSpec (N := N) (s := s) (draws := draws)
    n a b V hN nonsingular
  let rejected :=
    (Finset.range ν0 ×ˢ (Finset.univ : Finset (Fin draws → A))).filter
      (fun pair => ¬ R.Acc
        (ECDLP.L114.trans ev (machineHistoryOracle n a b)
          (R.shift (pair.1 : ℤ)) [] draws pair.2))
  have acceptanceCap :
      (rejected.card : ℝ) *
        Real.exp (((2 * sInf {B | p ≤ B ^ (n + 1)} + s : ℕ) : ℝ) / 4) ≤
          ν0 * (Fintype.card A : ℝ) ^ draws := by
    exact machineRoundSpec_pair_acceptance_cap_bound hp2 n a b a_lt b_lt T
      cardBelow minimalRoot rootCovers memberBound nonsingular V hN ev
      evSurjective ν0 c cNonnegative cAtMostOne coverage enoughDraws
  have combined := failure_bound_of_rat_round_and_cap failed.card rejected.card
    (ν0 * Fintype.card A ^ draws) singular lattice
    (((2 * sInf {B | p ≤ B ^ (n + 1)} + s : ℕ) : ℝ) / 4)
    roundBound
  apply combined
  simpa only [Nat.cast_mul, Nat.cast_pow] using acceptanceCap

open Classical in
/-- Complete explicit failure bound for the actual machine round.  This
specializes the pinned three-event `round_failure_le`: nonacceptance is
exponentially capped, while planted-block singularity and local-lattice
generation retain their exact checked terms. -/
theorem machineRoundSpec_total_failure_bound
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
    (I : Finset ι) (ν0 : ℕ)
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
        c * draws) :
    let V : Fin 4 → (ECDLP.L51.Wc p a b).toAffine.Point := ![H1, H2, P, Q]
    let R := machineRoundSpec (N := N) (s := s) (draws := draws)
      n a b V hN nonsingular
    let Ω := Fin draws → (Fin 4 → ZMod N)
    let failed :=
      ((Finset.range ν0 ×ˢ (Finset.univ : Finset Ω)).filter (fun pair =>
        ¬ R.Acc (ECDLP.L114.trans (ECDLP.L114.evG V hN) R.Orc
            (R.shift pair.1) [] draws pair.2) ∨
        (∃ l ∈ I.image ℓ, (l : ℤ) ∣
          (R.Ttop (ECDLP.L114.trans (ECDLP.L114.evG V hN) R.Orc
              (R.shift pair.1) [] draws pair.2) -
            Matrix.scalar (Fin (2 * sInf {B | p ≤ B ^ (n + 1)}))
              (pair.1 : ℤ)).det) ∨
        ∃ i ∈ I, ¬ ECDLP.L114.GoodAt H1 H2 P Q hN R q i (hqM i)
          (pair.1 : ℤ) pair.2))
    (failed.card : ℝ) ≤
      (ν0 * Fintype.card (Fin 4 → ZMod N) ^ draws : ℕ) /
        Real.exp (((2 * sInf {B | p ≤ B ^ (n + 1)} + s : ℕ) : ℝ) / 4) +
      ((((I.card * (2 * sInf {B | p ≤ B ^ (n + 1)})) *
        Fintype.card Ω : ℕ) : ℚ) : ℝ) +
      (((∑ i ∈ I, (1 : ℚ) / D i) *
        (ν0 * Fintype.card Ω)) : ℚ) := by
  dsimp only
  let V : Fin 4 → (ECDLP.L51.Wc p a b).toAffine.Point := ![H1, H2, P, Q]
  let R := machineRoundSpec (N := N) (s := s) (draws := draws)
    n a b V hN nonsingular
  let Ω := Fin draws → (Fin 4 → ZMod N)
  let failed : Finset (ℕ × Ω) :=
    ((Finset.range ν0 ×ˢ (Finset.univ : Finset Ω)).filter (fun pair =>
      ¬ R.Acc (ECDLP.L114.trans (ECDLP.L114.evG V hN) R.Orc
          (R.shift pair.1) [] draws pair.2) ∨
      (∃ l ∈ I.image ℓ, (l : ℤ) ∣
        (R.Ttop (ECDLP.L114.trans (ECDLP.L114.evG V hN) R.Orc
            (R.shift pair.1) [] draws pair.2) -
          Matrix.scalar (Fin (2 * sInf {B | p ≤ B ^ (n + 1)}))
            (pair.1 : ℤ)).det) ∨
      ∃ i ∈ I, ¬ ECDLP.L114.GoodAt H1 H2 P Q hN R q i (hqM i)
        (pair.1 : ℤ) pair.2))
  have roundBound := ECDLP.L114.round_failure_le H1 H2 P Q hN R hsurj
    q ℓ v hq0 hpow hprime hqM hcop I ν0 hbig D hD hGen
  apply machineRoundSpec_total_failure_of_round_bound hp2 n a b a_lt b_lt T
    cardBelow minimalRoot rootCovers memberBound nonsingular V hN
    (ECDLP.L114.evG V hN) hsurj ν0 c cNonnegative cAtMostOne coverage
    enoughDraws failed
    ((((I.card * (2 * sInf {B | p ≤ B ^ (n + 1)})) *
      Fintype.card Ω : ℕ) : ℚ))
    ((∑ i ∈ I, (1 : ℚ) / D i) * (ν0 * Fintype.card Ω))
  convert roundBound using 1
  simp only [V, R, Ω, machineRoundSpec, ECDLP.L116.algSpec,
    ECDLP.L116.mkSpec, Nat.cast_mul]
  congr 1

end TensorBoundaryBounds
