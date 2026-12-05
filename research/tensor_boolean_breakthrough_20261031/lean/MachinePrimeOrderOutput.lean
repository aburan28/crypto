import MachinePrimeOrderSchedule
import MachineRoundOutput

namespace TensorBoundaryBounds

open Classical in
/-- In the prime-order singleton specialization every local factor is selected,
so the complementary Pohlig--Hellman branch is empty. One Howell result then
feeds the checked CRT/final phase and returns a verified discrete logarithm. -/
theorem machineRoundSpec_primeOrder_output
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
        c * draws)
    (d : ℤ) (hQ : Q = d • P) :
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
    ∃ ν : ℕ, ν < 8 * B ∧ ∃ tags : Ω,
      R.Acc (ECDLP.L114.trans (ECDLP.L114.evG V hN) R.Orc
        (R.shift ν) [] draws tags) ∧
      ¬ (N : ℤ) ∣
        (R.Ttop (ECDLP.L114.trans (ECDLP.L114.evG V hN) R.Orc
            (R.shift ν) [] draws tags) -
          Matrix.scalar (Fin (2 * B)) (ν : ℤ)).det ∧
      ∀ res : Fin 1 → Option ℤ,
        (∀ i : Fin 1, ECDLP.L114.HowellSpec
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
  have success := machineRoundSpec_primeOrder_positive_success hp2 n a b
    a_lt b_lt T cardBelow minimalRoot rootCovers memberBound nonsingular
    H1 H2 P Q hN hsurj enoughSlack largeOrder c cNonnegative cAtMostOne
    coverage enoughDraws
  dsimp only at success
  obtain ⟨hpair, hNprod, ν, hν, tags, hAcc, hBlock, hGood⟩ := success
  refine ⟨ν, hν, tags, hAcc, hBlock, ?_⟩
  intro res hHow
  have hq0 : ∀ i, q i ≠ 0 := fun _ =>
    (Fact.out : N.Prime).ne_zero
  exact ECDLP.L114.round_output H1 H2 P Q hN R q hq0 hpair hNprod
    hqM d hQ (ν : ℤ) tags (Finset.univ : Finset (Fin 1))
    (fun i hi => hGood i) res (fun i hi => hHow i)
    (fun i hi => (hi (Finset.mem_univ i)).elim)

end TensorBoundaryBounds
