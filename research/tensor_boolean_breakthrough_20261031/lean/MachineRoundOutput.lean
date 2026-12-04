import MachineParameterSchedule

namespace TensorBoundaryBounds

open Classical in
/-- The explicit prime-power schedule supplies a successful actual machine
round.  Any local results satisfying the pinned Howell and Pohlig--Hellman
specifications then make the checked CRT/final phase return a discrete log. -/
theorem machineRoundSpec_scheduled_output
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
    (hpair : Pairwise (Function.onFun Nat.Coprime q))
    (hNprod : N = ∏ j, q j)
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
        c * draws)
    (d : ℤ) (hQ : Q = d • P) :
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
      ∀ res : ι → Option ℤ,
        (∀ i ∈ I, ECDLP.L114.HowellSpec
          (ECDLP.L114.combHom
            (ECDLP.L114.rho (Dvd.intro _ (hqM i)))
            (ECDLP.L114.kerMat (q i)
              (R.Ttop (ECDLP.L114.trans (ECDLP.L114.evG V hN) R.Orc
                (R.shift (ν : ℤ)) [] draws tags))
              (R.Rint (ECDLP.L114.trans (ECDLP.L114.evG V hN) R.Orc
                (R.shift (ν : ℤ)) [] draws tags)) (ν : ℤ))
            (fun r => tags (R.pos
              (ECDLP.L114.trans (ECDLP.L114.evG V hN) R.Orc
                (R.shift (ν : ℤ)) [] draws tags) r)))
          (res i)) →
        (∀ i, i ∉ I → ∃ z, res i = some z ∧
          (addOrderOf (ECDLP.L114.cofac q i • P) : ℤ) ∣ z - d) →
        ∃ o, ECDLP.L114.runFinal q P Q res = some o ∧ o • P = Q := by
  dsimp only
  let V : Fin 4 → (ECDLP.L51.Wc p a b).toAffine.Point := ![H1, H2, P, Q]
  let R := machineRoundSpec (N := N) (s := s) (draws := draws)
    n a b V hN nonsingular
  have success := machineRoundSpec_scheduled_positive_success hp2 n a b
    a_lt b_lt T cardBelow minimalRoot rootCovers memberBound nonsingular
    H1 H2 P Q hN hsurj q ℓ v hq0 hpow hprime hqM hcop I ν0
    ν0Positive hbig enoughSlack enoughSamples largePrimePowers c
    cNonnegative cAtMostOne coverage enoughDraws
  dsimp only at success
  obtain ⟨ν, hν, tags, hAcc, hBlock, hGood⟩ := success
  refine ⟨ν, hν, tags, hAcc, hBlock, ?_⟩
  intro res hHow hPH
  exact ECDLP.L114.round_output H1 H2 P Q hN R q hq0 hpair hNprod
    hqM d hQ (ν : ℤ) tags I hGood res hHow hPH

end TensorBoundaryBounds
