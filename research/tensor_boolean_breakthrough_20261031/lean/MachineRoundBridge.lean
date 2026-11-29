import MachineCollectorBridge
import ECDLPv2.L116_Alg
import ECDLPv2.L114_Main

namespace TensorBoundaryBounds

open scoped BigOperators

theorem machineRootBase_pos {p : ℕ} [Fact p.Prime] (n : ℕ) :
    0 < sInf {B | p ≤ B ^ (n + 1)} := by
  have hp : 0 < p := (Fact.out : p.Prime).pos
  have rootCovers : p ≤ (sInf {B | p ≤ B ^ (n + 1)}) ^ (n + 1) := by
    simpa [ECDLP.L51.Bd] using ECDLP.L51.Bd_mem hp n
  by_contra notPositive
  have rootZero : sInf {B | p ≤ B ^ (n + 1)} = 0 :=
    Nat.eq_zero_of_not_pos notPositive
  rw [rootZero] at rootCovers
  simp at rootCovers
  omega

noncomputable def machineDefaultLabels {p : ℕ} [Fact p.Prime] (n : ℕ) :
    Fin (n + 1) → Fin (2 * sInf {B | p ≤ B ^ (n + 1)}) :=
  fun _ => ⟨0, Nat.mul_pos (by omega) (machineRootBase_pos n)⟩

/-- The actual structured machine output packaged as the concrete pinned v2
round.  Its row relation is discharged by `machineHistoryOracle_hOrc`. -/
noncomputable def machineRoundSpec
    {p : ℕ} [Fact p.Prime] {N s draws : ℕ} [NeZero N] [NeZero draws]
    (n a b : ℕ)
    (V : Fin 4 → (ECDLP.L51.Wc p a b).toAffine.Point)
    (hN : ∀ R : (ECDLP.L51.Wc p a b).toAffine.Point, N • R = 0)
    (nonsingular : (ECDLP.L51.Wc p a b).Δ ≠ 0) :
    ECDLP.L114.RoundSpec V hN
      (2 * sInf {B | p ≤ B ^ (n + 1)}) s draws
      (MachineDecompositionAnswer n) :=
  ECDLP.L116.algSpec V hN
    (pointOfCanonicalLabel (ECDLP.L51.Wc p a b)
      (sInf {B | p ≤ B ^ (n + 1)}))
    (machineHistoryOracle n a b)
    (machineAnswerDecoder (sInf {B | p ≤ B ^ (n + 1)}) n)
    (machineDefaultLabels n) (machineHistoryOracle_hOrc n a b nonsingular)

theorem machineRoundSpec_acceptance
    {p : ℕ} [Fact p.Prime] {N s draws : ℕ} [NeZero N] [NeZero draws]
    (n a b : ℕ)
    (V : Fin 4 → (ECDLP.L51.Wc p a b).toAffine.Point)
    (hN : ∀ R : (ECDLP.L51.Wc p a b).toAffine.Point, N • R = 0)
    (nonsingular : (ECDLP.L51.Wc p a b).Δ ≠ 0)
    (w : List (MachineDecompositionAnswer n)) :
    (machineRoundSpec (N := N) (s := s) (draws := draws)
      n a b V hN nonsingular).Acc w ↔
      ECDLP.L116.AccAlg
        (f := 2 * sInf {B | p ≤ B ^ (n + 1)}) (s := s) (Nd := draws)
        (machineAnswerDecoder (sInf {B | p ≤ B ^ (n + 1)}) n) w := by
  rfl

open Classical in
theorem machineRoundSpec_acceptance_cap_bound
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
    (ν : ℤ)
    (c : ℝ) (cNonnegative : 0 ≤ c) (cAtMostOne : c ≤ 1)
    (coverage : c * Fintype.card (ECDLP.L51.Wc p a b).toAffine.Point ≤
      (((decompositionCoverage (ECDLP.L51.Wc p a b).toAffine
        (fun x => x ∈ T ∧ x ≠ (T.card : ZMod p)) n).filter
        (fun R => R ≠ 0)).card : ℝ))
    (enoughDraws :
      2 * (((2 * sInf {B | p ≤ B ^ (n + 1)} + s : ℕ) : ℝ)) ≤
        c * draws) :
    ((Finset.univ.filter fun tags : Fin draws → A =>
        ¬ (machineRoundSpec (N := N) (s := s) (draws := draws)
          n a b V hN nonsingular).Acc
          (ECDLP.L114.trans ev (machineHistoryOracle n a b)
            ((machineRoundSpec (N := N) (s := s) (draws := draws)
              n a b V hN nonsingular).shift ν) []
            draws tags)).card : ℝ) *
      Real.exp (((2 * sInf {B | p ≤ B ^ (n + 1)} + s : ℕ) : ℝ) / 4) ≤
        (Fintype.card A : ℝ) ^ draws := by
  let R := machineRoundSpec (N := N) (s := s) (draws := draws)
    n a b V hN nonsingular
  have event_eq :
      (Finset.univ.filter fun tags : Fin draws → A =>
        ¬ R.Acc (ECDLP.L114.trans ev (machineHistoryOracle n a b)
          (R.shift ν) [] draws tags)).card =
      (Finset.univ.filter fun tags : Fin draws → A =>
        ¬ ECDLP.L116.AccAlg
          (f := 2 * sInf {B | p ≤ B ^ (n + 1)}) (s := s) (Nd := draws)
          (machineAnswerDecoder (sInf {B | p ≤ B ^ (n + 1)}) n)
          (ECDLP.L114.trans ev (machineHistoryOracle n a b)
            (R.shift ν) [] draws tags)).card := by
    congr 1
  change ((Finset.univ.filter fun tags : Fin draws → A =>
      ¬ R.Acc (ECDLP.L114.trans ev (machineHistoryOracle n a b)
        (R.shift ν) [] draws tags)).card : ℝ) * _ ≤ _
  rw [event_eq]
  exact machineDecompositionOracle_cap_bound hp2 n a b a_lt b_lt T
    cardBelow minimalRoot rootCovers memberBound nonsingular ev evSurjective
    (R.shift ν) c cNonnegative cAtMostOne coverage enoughDraws

open Classical in
/-- The adaptive acceptance bound lifted from each planted shift to the full
finite round space `[0, ν₀) × tags`. -/
theorem machineRoundSpec_pair_acceptance_cap_bound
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
    (((Finset.range ν0 ×ˢ (Finset.univ : Finset (Fin draws → A))).filter
        (fun pair => ¬ R.Acc
          (ECDLP.L114.trans ev (machineHistoryOracle n a b)
            (R.shift (pair.1 : ℤ)) [] draws pair.2))).card : ℝ) *
      Real.exp (((2 * sInf {B | p ≤ B ^ (n + 1)} + s : ℕ) : ℝ) / 4) ≤
        ν0 * (Fintype.card A : ℝ) ^ draws := by
  dsimp only
  let R := machineRoundSpec (N := N) (s := s) (draws := draws)
    n a b V hN nonsingular
  let bad : ℕ → Finset (Fin draws → A) := fun ν =>
    Finset.univ.filter fun tags => ¬ R.Acc
      (ECDLP.L114.trans ev (machineHistoryOracle n a b)
        (R.shift (ν : ℤ)) [] draws tags)
  have each : ∀ ν < ν0,
      ((bad ν).card : ℝ) *
        Real.exp ((2 * ((sInf {B : ℕ | p ≤ B ^ (n + 1)} : ℕ) : ℝ) + s) / 4) ≤
          (Fintype.card A : ℝ) ^ draws := by
    intro ν _
    simpa only [bad, R, Nat.cast_add, Nat.cast_mul, Nat.cast_ofNat] using
      (machineRoundSpec_acceptance_cap_bound hp2 n a b a_lt b_lt T
        cardBelow minimalRoot rootCovers memberBound nonsingular V hN ev
        evSurjective ν c cNonnegative cAtMostOne coverage enoughDraws)
  have pairCard :
      ((Finset.range ν0 ×ˢ (Finset.univ : Finset (Fin draws → A))).filter
        (fun pair => ¬ R.Acc
          (ECDLP.L114.trans ev (machineHistoryOracle n a b)
            (R.shift (pair.1 : ℤ)) [] draws pair.2))).card =
        ∑ ν ∈ Finset.range ν0, (bad ν).card := by
    let S : ℕ → (Fin draws → A) → Prop := fun ν tags =>
      ¬ R.Acc (ECDLP.L114.trans ev (machineHistoryOracle n a b)
        (R.shift (ν : ℤ)) [] draws tags)
    calc
      ((Finset.range ν0 ×ˢ (Finset.univ : Finset (Fin draws → A))).filter
          (fun pair => ¬ R.Acc
            (ECDLP.L114.trans ev (machineHistoryOracle n a b)
              (R.shift (pair.1 : ℤ)) [] draws pair.2))).card
        = ((Finset.range ν0 ×ˢ (Finset.univ : Finset (Fin draws → A))).filter
            (fun pair => S pair.1 pair.2)).card := by congr 1
      _ = ∑ ν ∈ Finset.range ν0,
          (Finset.univ.filter fun tags : Fin draws → A => S ν tags).card :=
        by
          convert ECDLP.L114.pairs_card ν0 S using 1
          apply Finset.sum_congr rfl
          intro ν _
          apply congrArg Finset.card
          ext tags
          simp only [Finset.mem_filter, Finset.mem_univ, true_and]
      _ = ∑ ν ∈ Finset.range ν0, (bad ν).card := by
        apply Finset.sum_congr rfl
        intro ν _
        apply congrArg Finset.card
        ext tags
        simp only [S, bad, Finset.mem_filter, Finset.mem_univ, true_and]
  rw [pairCard]
  push_cast
  rw [Finset.sum_mul]
  calc
    ∑ ν ∈ Finset.range ν0,
        (bad ν).card *
          Real.exp ((2 * ((sInf {B : ℕ | p ≤ B ^ (n + 1)} : ℕ) : ℝ) + s) / 4)
      ≤ ∑ _ν ∈ Finset.range ν0, (Fintype.card A : ℝ) ^ draws := by
        exact Finset.sum_le_sum fun ν hν => each ν (Finset.mem_range.1 hν)
    _ = ν0 * (Fintype.card A : ℝ) ^ draws := by simp

end TensorBoundaryBounds
