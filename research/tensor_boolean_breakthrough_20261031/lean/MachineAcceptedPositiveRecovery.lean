import MachineAcceptedGoodAtHowell
import MachinePrimeOrderSchedule

/-!
# Physical accepted recovery from a positive prime-order round

The checked singleton prime-order schedule supplies an accepted finite seed,
determinant nondivisibility, and `GoodAt`.  Composing those witnesses with the
physical accepted-row theorem constructs an executable Howell result whose
scalar solves the ECDLP instance.

Concrete counted point-query returns and their infinity-bit semantics remain
explicit inputs.  Coverage, draw, curve, group-surjectivity, and schedule
hypotheses also remain explicit.
-/

namespace TensorBoundaryBounds

open ECDLP.L114 ECDLP.L116

open Classical in
/-- The positive singleton-prime schedule discharges acceptance, determinant,
and `GoodAt` for physical accepted-row recovery. -/
theorem machineRoundSpec_primeOrder_physical_recovery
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
    (largeOrder : 8 * sInf {B | p ≤ B ^ (n + 1)} ≤ N)
    (c : ℝ) (cNonnegative : 0 ≤ c) (cAtMostOne : c ≤ 1)
    (coverage : c * Fintype.card (ECDLP.L51.Wc p a b).toAffine.Point ≤
      (((decompositionCoverage (ECDLP.L51.Wc p a b).toAffine
        (fun x => x ∈ T ∧ x ≠ (T.card : ZMod p)) n).filter
        (fun R => R ≠ 0)).card : ℝ))
    (enoughDraws :
      2 * (((2 * sInf {B | p ≤ B ^ (n + 1)} + s : ℕ) : ℝ)) ≤
        c * draws)
    (d : ℤ) (hQ : Q = d • P)
    {β : Type}
    (run : ℕ → (Fin draws → Fin 4 → ZMod N) →
      (Fin (2 * sInf {B | p ≤ B ^ (n + 1)}) ⊕ Fin s) →
        BooleanNetlist.Counted (Option (Bool × β)))
    (point : ℕ → (Fin draws → Fin 4 → ZMod N) →
      (Fin (2 * sInf {B | p ≤ B ^ (n + 1)}) ⊕ Fin s) → Bool × β)
    (hrun : ∀ ν tags i, (run ν tags i).value = some (point ν tags i))
    (hquery : ∀ ν tags i returned, (run ν tags i).value = some returned →
      let V : Fin 4 → (ECDLP.L51.Wc p a b).toAffine.Point := ![H1, H2, P, Q]
      let R := machineRoundSpec (N := N) (s := s) (draws := draws)
        n a b V hN nonsingular
      let history := ECDLP.L114.trans (ECDLP.L114.evG V hN) R.Orc
        (R.shift (ν : ℤ)) [] draws tags
      (returned.1 = true ↔
        (roundPrimeRelationRow (R.Ttop history) (R.Rint history) (ν : ℤ)
          (fun r => tags (R.pos history r)) i).residual V hN
          (pointOfCanonicalLabel (ECDLP.L51.Wc p a b)
            (sInf {B | p ≤ B ^ (n + 1)})) ≠ 0)) :
    let B := sInf {B | p ≤ B ^ (n + 1)}
    let V : Fin 4 → (ECDLP.L51.Wc p a b).toAffine.Point := ![H1, H2, P, Q]
    let R := machineRoundSpec (N := N) (s := s) (draws := draws)
      n a b V hN nonsingular
    let Ω := Fin draws → Fin 4 → ZMod N
    ∃ ν : ℕ, ν < 8 * B ∧ ∃ tags : Ω,
      let history := ECDLP.L114.trans (ECDLP.L114.evG V hN) R.Orc
        (R.shift (ν : ℤ)) [] draws tags
      R.Acc history ∧
      ¬ (N : ℤ) ∣
        (R.Ttop history - Matrix.scalar (Fin (2 * B)) (ν : ℤ)).det ∧
      ∃ z : ZMod N,
        PrimeHowell.fieldHowell
          (ECDLP.L114.combHom (AddMonoidHom.id _)
            (ECDLP.L114.kerMat N (R.Ttop history) (R.Rint history) (ν : ℤ))
            (fun r => tags (R.pos history r))) = some z ∧
        z.val • P = Q := by
  dsimp only
  let B := sInf {B | p ≤ B ^ (n + 1)}
  let V : Fin 4 → (ECDLP.L51.Wc p a b).toAffine.Point := ![H1, H2, P, Q]
  let R := machineRoundSpec (N := N) (s := s) (draws := draws)
    n a b V hN nonsingular
  have success := machineRoundSpec_primeOrder_positive_success hp2 n a b
    a_lt b_lt T cardBelow minimalRoot rootCovers memberBound nonsingular
    H1 H2 P Q hN hsurj enoughSlack largeOrder c cNonnegative cAtMostOne
    coverage enoughDraws
  dsimp only at success
  obtain ⟨_hpair, _hprod, ν, hν, tags, hAcc, hdet, hGood⟩ := success
  let history := ECDLP.L114.trans (ECDLP.L114.evG V hN) R.Orc
    (R.shift (ν : ℤ)) [] draws tags
  obtain ⟨z, hz, hzQ⟩ := physicalAcceptedCollectedPrimeRecovery_of_good
    H1 H2 P Q hN
    (pointOfCanonicalLabel (ECDLP.L51.Wc p a b) B)
    (machineHistoryOracle n a b)
    (machineAnswerDecoder B n)
    (machineDefaultLabels n)
    (machineHistoryOracle_hOrc n a b nonsingular)
    (ν : ℤ) tags history rfl hAcc
    (R.Ttop history) (R.Rint history) ⟨rfl, rfl⟩
    (run ν tags) (point ν tags) (hrun ν tags)
    (fun i returned hreturned => hquery ν tags i returned hreturned)
    hdet d hQ (hGood 0)
  exact ⟨ν, hν, tags, hAcc, hdet, z, hz, hzQ⟩

end TensorBoundaryBounds

#print axioms TensorBoundaryBounds.machineRoundSpec_primeOrder_physical_recovery
