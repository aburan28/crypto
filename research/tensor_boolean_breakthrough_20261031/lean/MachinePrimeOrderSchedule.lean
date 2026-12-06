import MachineParameterSchedule

namespace TensorBoundaryBounds

open Classical in
/-- For a prime-order group, the singleton factorization and the concrete
choice `ν₀ = 8B` reduce all selected-factor schedule conditions to
`8B ≤ N` and `s ≥ 4`. -/
theorem machineRoundSpec_primeOrder_positive_success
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
    (enoughSlack : 4 ≤ s)
    (largeOrder :
      8 * sInf {B | p ≤ B ^ (n + 1)} ≤ N)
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
    Pairwise (Function.onFun Nat.Coprime q) ∧
    N = ∏ j, q j ∧
    ∃ ν : ℕ, ν < 8 * B ∧ ∃ tags : Ω,
      R.Acc (ECDLP.L114.trans (ECDLP.L114.evG V hN) R.Orc
        (R.shift ν) [] draws tags) ∧
      ¬ (N : ℤ) ∣
        (R.Ttop (ECDLP.L114.trans (ECDLP.L114.evG V hN) R.Orc
            (R.shift ν) [] draws tags) -
          Matrix.scalar (Fin (2 * B)) (ν : ℤ)).det ∧
      ∀ i : Fin 1, ECDLP.L114.GoodAt H1 H2 P Q hN R q i (hqM i)
        (ν : ℤ) tags := by
  dsimp only
  let B := sInf {B | p ≤ B ^ (n + 1)}
  let q : Fin 1 → ℕ := fun _ => N
  let e : Fin 1 → ℕ := fun _ => 1
  have hq0 : ∀ i, q i ≠ 0 := fun _ =>
    (Fact.out : N.Prime).ne_zero
  have hpow : ∀ i, q i = q i ^ e i := by
    intro i
    simp [e]
  have hprime : ∀ i, (q i).Prime := fun _ => Fact.out
  have hpair : Pairwise (Function.onFun Nat.Coprime q) := by
    intro i j hij
    exact (hij (Subsingleton.elim i j)).elim
  have hNprod : N = ∏ j, q j := by
    simp [q]
  have hqM : ∀ i, q i * ECDLP.L114.cofac q i = N := by
    intro i
    fin_cases i
    simp [q, ECDLP.L114.cofac]
  have hcop : ∀ i, Nat.Coprime (ECDLP.L114.cofac q i) (q i) := by
    intro i
    fin_cases i
    simp [q, ECDLP.L114.cofac]
  have ν0Positive : 0 < 8 * B :=
    Nat.mul_pos (by omega) (machineRootBase_pos (p := p) n)
  have hbig : ∀ i ∈ (Finset.univ : Finset (Fin 1)), 8 * B ≤ q i := by
    intro i hi
    simpa [q] using largeOrder
  have enoughSamples :
      4 * ((Finset.univ : Finset (Fin 1)).card * (2 * B)) ≤ 8 * B := by
    simp
    omega
  have largePrimePower : ∀ i ∈ (Finset.univ : Finset (Fin 1)),
      8 * (Finset.univ : Finset (Fin 1)).card ≤ q i ^ (s - 3) := by
    intro i hi
    have eightLe : 8 ≤ N := by
      have BPositive := machineRootBase_pos (p := p) n
      omega
    have exponentNonzero : s - 3 ≠ 0 := by omega
    have NlePower : N ≤ N ^ (s - 3) :=
      le_self_pow (by omega) exponentNonzero
    simpa [q] using eightLe.trans NlePower
  have hsurj' := hsurj
  have success := machineRoundSpec_scheduled_positive_success hp2 n a b
    a_lt b_lt T cardBelow minimalRoot rootCovers memberBound nonsingular
    H1 H2 P Q hN hsurj' q q e hq0 hpow hprime hqM hcop
    (Finset.univ : Finset (Fin 1)) (8 * B) ν0Positive hbig enoughSlack
    enoughSamples largePrimePower c cNonnegative cAtMostOne coverage enoughDraws
  dsimp only at success
  obtain ⟨ν, hν, tags, hAcc, hBlock, hGood⟩ := success
  refine ⟨hpair, hNprod, ν, hν, tags, hAcc, ?_,
    fun i => hGood i (Finset.mem_univ i)⟩
  simpa [q] using hBlock

end TensorBoundaryBounds
