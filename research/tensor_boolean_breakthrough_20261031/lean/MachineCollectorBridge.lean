import MachineLabelRecode
import CollectorBinding

namespace TensorBoundaryBounds

open scoped BigOperators

def tupleOfList? {α : Type*} (arity : ℕ) (values : List α) :
    Option (Fin arity → α) :=
  if count : values.length = arity then
    some fun i => values.get ⟨i.val, by omega⟩
  else none

theorem tupleOfList?_ofFn {α : Type*} {arity : ℕ}
    (values : Fin arity → α) :
    tupleOfList? arity (List.ofFn values) = some values := by
  simp [tupleOfList?]

abbrev MachineDecompositionAnswer (n : ℕ) :=
  Option (ParsedMachineWitness (n + 1))

/-- Turn the structured machine output into a history-dependent oracle.

The explicit `R = 0` rejection is necessary: the upstream coordinate encoding
uses `(0, 0)` for the point at infinity, which can also be the coordinates of
an affine point.  Without this guard a decomposition of that affine point
could be misattributed to the identity. -/
noncomputable def machineHistoryOracle {p : ℕ} [Fact p.Prime]
    (n a b : ℕ) :
    List (MachineDecompositionAnswer n) →
      (ECDLP.L51.Wc p a b).toAffine.Point → MachineDecompositionAnswer n :=
  fun _ R => if R = 0 then none else parsedLexLeast n
    (p, a, b, (ECDLP.L30.coord _ R).1.val,
      (ECDLP.L30.coord _ R).2.val, [])

def machineAnswerDecoder (B n : ℕ) :
    MachineDecompositionAnswer n →
      Option (Fin (n + 1) → Fin (2 * B))
  | none => none
  | some witness => do
      let labels ← decodeMachineLabels B (Nat.size B) (n + 1) witness.bits
      tupleOfList? (n + 1) labels

theorem machineHistoryOracle_hOrc {p : ℕ} [Fact p.Prime]
    (n a b : ℕ)
    (nonsingular : (ECDLP.L51.Wc p a b).Δ ≠ 0) :
    let B := sInf {B | p ≤ B ^ (n + 1)}
    ∀ (history : List (MachineDecompositionAnswer n))
      (R : (ECDLP.L51.Wc p a b).toAffine.Point)
      (labels : Fin (n + 1) → Fin (2 * B)),
      machineAnswerDecoder B n (machineHistoryOracle n a b history R) =
          some labels →
        ∑ j, pointOfCanonicalLabel (ECDLP.L51.Wc p a b) B
          (labels j) = R := by
  dsimp only
  intro history R labels answer
  have Rnz : R ≠ 0 := by
    intro zero
    subst R
    simp [machineHistoryOracle, machineAnswerDecoder] at answer
  unfold machineHistoryOracle at answer
  rw [if_neg Rnz] at answer
  cases parsedAnswer : parsedLexLeast n
      (p, a, b, (ECDLP.L30.coord (ECDLP.L51.Wc p a b).toAffine R).1.val,
        (ECDLP.L30.coord (ECDLP.L51.Wc p a b).toAffine R).2.val, []) with
  | none => simp [machineAnswerDecoder, parsedAnswer] at answer
  | some witness =>
      have sound := parsedLexLeast_row_sound n a b R Rnz nonsingular
        witness parsedAnswer
      obtain ⟨soundLabels, parsed, sum_eq⟩ := sound
      rw [parsedAnswer] at answer
      unfold machineAnswerDecoder at answer
      simp only at answer
      rw [parsed] at answer
      change tupleOfList? (n + 1) (List.ofFn soundLabels) = some labels at answer
      rw [tupleOfList?_ofFn] at answer
      have labels_eq : labels = soundLabels := Option.some.inj answer.symm
      simpa [labels_eq] using sum_eq

theorem parsedLexLeast_isSome_of_lexLeast_isSome
    (n : ℕ) (x : ECDLP.Inst)
    (someAnswer : (ECDLP.lexLeast (n + 1) x).isSome = true) :
    (parsedLexLeast n x).isSome = true := by
  have sameCode := encodeParsedMachineOutput_parsedLexLeast n x
  cases parsedResult : parsedLexLeast n x with
  | some witness => rfl
  | none =>
      rw [parsedResult] at sameCode
      cases rawResult : ECDLP.lexLeast (n + 1) x with
      | none => simp [rawResult] at someAnswer
      | some bits =>
          rw [rawResult] at sameCode
          simp [encodeParsedMachineOutput, ECDLP.encOut] at sameCode

theorem machineAnswerDecoder_accepts_of_strings_nonempty
    {p : ℕ} [Fact p.Prime] (n a b : ℕ)
    (R : (ECDLP.L51.Wc p a b).toAffine.Point) (R_nonzero : R ≠ 0)
    (nonsingular : (ECDLP.L51.Wc p a b).Δ ≠ 0)
    (nonempty : (ECDLP.strings (n + 1)
      (p, a, b, (ECDLP.L30.coord _ R).1.val,
        (ECDLP.L30.coord _ R).2.val, [])).Nonempty)
    (history : List (MachineDecompositionAnswer n)) :
    (machineAnswerDecoder (sInf {B | p ≤ B ^ (n + 1)}) n
      (machineHistoryOracle n a b history R)).isSome = true := by
  have rawSome := ECDLP.lexLeast_isSome (n + 1)
    (p, a, b, (ECDLP.L30.coord _ R).1.val,
      (ECDLP.L30.coord _ R).2.val, []) nonempty
  have structuredSome := parsedLexLeast_isSome_of_lexLeast_isSome n
    (p, a, b, (ECDLP.L30.coord _ R).1.val,
      (ECDLP.L30.coord _ R).2.val, []) rawSome
  cases result : parsedLexLeast n
      (p, a, b, (ECDLP.L30.coord _ R).1.val,
        (ECDLP.L30.coord _ R).2.val, []) with
  | none => simp [result] at structuredSome
  | some witness =>
      obtain ⟨labels, parsed, _⟩ :=
        parsedLexLeast_row_sound n a b R R_nonzero nonsingular witness result
      unfold machineHistoryOracle
      rw [if_neg R_nonzero, result]
      unfold machineAnswerDecoder
      simp only
      rw [parsed]
      change (tupleOfList? (n + 1) (List.ofFn labels)).isSome = true
      rw [tupleOfList?_ofFn]
      rfl

/-- The endpoint-removed semantic coverage set is contained in the set of
targets accepted by the actual machine-output decoder, for every history. -/
theorem endpoint_removed_machineAcceptance_lower_bound
    {p : ℕ} [Fact p.Prime] (hp2 : p ≠ 2) (n a b : ℕ)
    (a_lt : a < p) (b_lt : b < p)
    (T : Finset (ZMod p))
    (cardBelow : T.card < p)
    (minimalRoot : (T.card - 1) ^ (n + 1) < p)
    (rootCovers : p ≤ T.card ^ (n + 1))
    (memberBound : ∀ x ∈ T, x.val ≤ T.card)
    (nonsingular : (ECDLP.L51.Wc p a b).Δ ≠ 0) :
    ∀ history : List (MachineDecompositionAnswer n),
      ((decompositionCoverage (ECDLP.L51.Wc p a b).toAffine
        (fun x => x ∈ T ∧ x ≠ (T.card : ZMod p)) n).filter
        (fun R => R ≠ 0)).card ≤
      (Finset.univ.filter fun R : (ECDLP.L51.Wc p a b).toAffine.Point =>
        (machineAnswerDecoder (sInf {B | p ≤ B ^ (n + 1)}) n
          (machineHistoryOracle n a b history R)).isSome = true).card := by
  intro history
  apply Finset.card_le_card
  intro R hR
  simp only [Finset.mem_filter, Finset.mem_univ, true_and] at hR ⊢
  apply machineAnswerDecoder_accepts_of_strings_nonempty n a b R hR.2
    nonsingular _ history
  have p_three : 3 ≤ p := by
    have prime := (Fact.out : p.Prime)
    have p_two := prime.two_le
    omega
  have disc_nonzero :
      ECDLP.L43.disc (a : ZMod p) (b : ZMod p) ≠ 0 := by
    have delta := (ECDLP.L76.delta_ne_iff p p_three a b).1 nonsingular
    simpa [ECDLP.L43.disc] using delta
  have decomposition := hR.1
  simp only [decompositionCoverage, Finset.mem_filter, Finset.mem_univ,
    true_and] at decomposition
  change (ECDLP.L46.Dec
    (ECDLP.L43.shortW (a : ZMod p) (b : ZMod p))
    (fun x => x ∈ T ∧ x ≠ (T.card : ZMod p)) n R).Nonempty at decomposition
  have language := strings_nonempty_of_endpoint_removed_dec hp2 n
    (a : ZMod p) (b : ZMod p) T cardBelow minimalRoot rootCovers
    memberBound R hR.2 disc_nonzero decomposition
  simpa only [ECDLP.L51.Wc, ECDLP.L43.shortW,
    ZMod.val_natCast_of_lt a_lt, ZMod.val_natCast_of_lt b_lt] using language

open Classical in
/-- Chernoff-style collector cap bound for the actual structured machine
output and its direct label decoder.  This replaces the earlier semantic
finite-choice decomposition oracle at the collector boundary. -/
theorem machineDecompositionOracle_cap_bound
    {p : ℕ} [Fact p.Prime] (hp2 : p ≠ 2) (n a b : ℕ)
    (a_lt : a < p) (b_lt : b < p)
    (T : Finset (ZMod p))
    (cardBelow : T.card < p)
    (minimalRoot : (T.card - 1) ^ (n + 1) < p)
    (rootCovers : p ≤ T.card ^ (n + 1))
    (memberBound : ∀ x ∈ T, x.val ≤ T.card)
    (nonsingular : (ECDLP.L51.Wc p a b).Δ ≠ 0)
    {A : Type*} [AddCommGroup A] [Fintype A]
    (ev : A →+ (ECDLP.L51.Wc p a b).toAffine.Point)
    (evSurjective : Function.Surjective ev)
    {s draws : ℕ} [NeZero draws]
    (shift : List (MachineDecompositionAnswer n) →
      (ECDLP.L51.Wc p a b).toAffine.Point)
    (c : ℝ) (cNonnegative : 0 ≤ c) (cAtMostOne : c ≤ 1)
    (coverage : c * Fintype.card (ECDLP.L51.Wc p a b).toAffine.Point ≤
      (((decompositionCoverage (ECDLP.L51.Wc p a b).toAffine
        (fun x => x ∈ T ∧ x ≠ (T.card : ZMod p)) n).filter
        (fun R => R ≠ 0)).card : ℝ))
    (enoughDraws :
      2 * (((2 * sInf {B | p ≤ B ^ (n + 1)} + s : ℕ) : ℝ)) ≤
        c * draws) :
    ((Finset.univ.filter fun tags : Fin draws → A =>
        ¬ ECDLP.L116.AccAlg
          (f := 2 * sInf {B | p ≤ B ^ (n + 1)}) (s := s)
          (Nd := draws)
          (machineAnswerDecoder (sInf {B | p ≤ B ^ (n + 1)}) n)
          (ECDLP.L114.trans ev (machineHistoryOracle n a b) shift []
            draws tags)).card : ℝ) *
      Real.exp (((2 * sInf {B | p ≤ B ^ (n + 1)} + s : ℕ) : ℝ) / 4) ≤
        (Fintype.card A : ℝ) ^ draws := by
  apply ECDLP.L116.cap_bound ev evSurjective
    (machineHistoryOracle n a b) shift
    (machineAnswerDecoder (sInf {B | p ≤ B ^ (n + 1)}) n)
    c cNonnegative cAtMostOne
  · intro history
    have countBound := endpoint_removed_machineAcceptance_lower_bound hp2 n a b
      a_lt b_lt T cardBelow minimalRoot rootCovers memberBound nonsingular history
    have countBoundReal :
        ((((decompositionCoverage (ECDLP.L51.Wc p a b).toAffine
          (fun x => x ∈ T ∧ x ≠ (T.card : ZMod p)) n).filter
          (fun R => R ≠ 0)).card : ℕ) : ℝ) ≤
        ((Finset.univ.filter fun R : (ECDLP.L51.Wc p a b).toAffine.Point =>
          (machineAnswerDecoder (sInf {B | p ≤ B ^ (n + 1)}) n
            (machineHistoryOracle n a b history R)).isSome = true).card : ℝ) := by
      exact_mod_cast countBound
    exact coverage.trans countBoundReal
  · exact enoughDraws

end TensorBoundaryBounds
